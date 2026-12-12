# Many independent chains of one setup, stored side by side. A chain is a `System` whose arrays
# are views into the batch's storage, its moves and observables are views into theirs, and
# `sweep!` runs on it unchanged: the physics has one implementation, and only the loop over
# chains differs between a CPU (a threaded loop, here) and a GPU (a kernel with one work-item
# per chain, in the KernelAbstractions extension). It depends on every earlier file.

"""
    ChainLayout

Where the chain index sits in the storage of a [`Chains`](@ref) batch: [`ChainLast`](@ref),
every chain one contiguous block, or [`ChainFirst`](@ref), neighbouring chains adjacent for
every entry. The physics reads a chain through views and does not see the layout.
"""
abstract type ChainLayout end

"""
    ChainLast()

Chain index slowest: each chain's arrays are one contiguous block, as those of a `System` of
its own. The layout for CPU threads, each of which runs a range of neighbouring chains; only
the chains at the ends of two ranges share cache lines.
"""
struct ChainLast <: ChainLayout end

"""
    ChainFirst()

Chain index fastest: the same entry of neighbouring chains is adjacent in memory, so GPU
work-items that read the same bead of their chains read one contiguous segment.
"""
struct ChainFirst <: ChainLayout end

"""An array of `R` copies of `a`, one per chain, laid out by `layout`; a cell (a `Ref`) becomes a vector."""
batched(::ChainLast, a::AbstractArray{T, N}, R::Int) where {T, N} = repeat(a, ntuple(_ -> 1, Val(N))..., R)
batched(::ChainFirst, a::AbstractArray{T, N}, R::Int) where {T, N} = repeat(reshape(a, 1, size(a)...), R, ntuple(_ -> 1, Val(N))...)
batched(::ChainLayout, a::Ref, R::Int) = fill(a[], R)

"""The part of a batched array `A` that belongs to chain `c`: a view of one copy."""
@inline chain_view(::ChainLast, A::AbstractArray{T, N}, c::Int) where {T, N} = view(A, ntuple(_ -> Colon(), Val(N - 1))..., c)
@inline chain_view(::ChainFirst, A::AbstractArray{T, N}, c::Int) where {T, N} = view(A, c, ntuple(_ -> Colon(), Val(N - 1))...)

# The stream label of the choices of chain c when it does not share them: above every chain.
const OWN_CHOICES = UInt64(1) << 63

# The fields of a struct of arrays, as a tuple, to batch and to view them one by one.
fields(x) = ntuple(i -> getfield(x, i), Val(nfields(x)))

"""
    Chains(s::System, moves::Tuple, observables::Tuple; count, layout = ChainLast(),
           shared_choices = true, initial_extent)

`count` independent chains of the setup of `s` (potential, interaction, action, N, M, β, L,
dim, λ), each with the moves `moves` and the observables `observables`, stored side by side
so that they run together: on CPU threads, or with `Adapt.adapt(CuArray, chains)` and
KernelAbstractions loaded, one GPU work-item per chain. [`thermalise!`](@ref) and
[`measure!`](@ref) take the chains alone, and [`estimate`](@ref)`(chains, i)` combines
observable `i` over them.

Every chain starts from its own initial configuration, drawn as for a [`System`](@ref) with
`initial_extent` (the default of `System`), and tunes its own move sizes from those of
`moves`. Its random numbers come from Philox4x32-10 streams ([`PhiloxStream`](@ref)) keyed by
`rng_seed(s)` and labelled by the chain index, so the chain is the same on every device and
is resumed exactly from its stored counters.

The choices that do not depend on the configuration (which move, which window, which
particle) come with `shared_choices = true` from one stream that all chains follow, so they
take the same branches side by side. Each chain then mixes the same reversible kernels in the
same order, which leaves the equilibrium distribution of every chain stationary and the
chains independent given the choices (docs/derivations.md §24). With `false` every chain
draws them from a stream of its own.

The chains hold a canonical system in the Z sector: the ensemble of `s` must be
[`Canonical`](@ref), the moves among [`Displace`](@ref), [`Reshape`](@ref) and
[`Permute`](@ref), and the observables [`ThermodynamicEnergy`](@ref); anything else throws an
`ArgumentError`.
"""
struct Chains{L <: ChainLayout, S <: NamedTuple, T <: NamedTuple, W <: Tuple, F <: Tuple, K <: NamedTuple, MV <: Tuple, OB <: Tuple}
    layout::L
    setup::S          # the scalar setup shared by every chain: dim, M, β, τ, L, λ, models and seed
    arrays::T         # r, pot, radius, pairs, next, state of the System, with a chain index
    work::W           # the fields of the Workspace in their order, with a chain index
    forces::F         # the fields of the ForceCache in their order, with a chain index
    counters::K       # rng and choices: the block counters of the two streams of every chain
    key::UInt64
    shared::Bool
    moves::MV         # the moves, every mutable entry with a chain index
    observables::OB   # the observables, every accumulator with a chain index
end

function Chains(
        s::System, moves::Tuple, observables::Tuple; count::Integer, layout::ChainLayout = ChainLast(),
        shared_choices::Bool = true,
        initial_extent::Real = min(s.L / 2, 3 * cloud_size(s.potential, s.λ, s.β)),
    )
    count >= 1 || throw(ArgumentError("need at least one chain, got count = $count"))
    s.ensemble isa Canonical || throw(ArgumentError("Chains holds canonical systems only"))
    0 < initial_extent <= s.L / 2 || throw(ArgumentError("initial_extent must lie in (0, L/2]"))
    isempty(moves) && throw(ArgumentError("need at least one move"))
    all(m -> m isa Displace || m isa Reshape || m isa Permute, moves) ||
        throw(ArgumentError("Chains applies Displace, Reshape and Permute only"))
    all(o -> o isa ThermodynamicEnergy, observables) ||
        throw(ArgumentError("Chains measures ThermodynamicEnergy only"))
    R = Int(count)
    n = capacity(s)
    setup = (; s.dim, s.M, s.β, s.τ, s.L, s.λ, s.potential, s.interaction, s.action, s.ensemble, s.seed)
    state = [nparticles(s); zeros(Int, STATE_ENTRIES - 1)]
    arrays = map(a -> batched(layout, a, R), (; r = zero(s.r), pot = zero(s.pot), radius = zero(s.radius), pairs = zero(s.pairs), next = collect(1:n), state))
    coupled = coupled_forces(s)
    work = map(a -> batched(layout, a, R), fields(Workspace(s.dim, s.M, n, interacting(s.interaction), coupled)))
    forces = map(a -> batched(layout, a, R), fields(ForceCache(s.dim, s.M, n, coupled)))
    counters = (rng = zeros(UInt64, R), choices = zeros(UInt64, R))
    seed = s.seed
    key = (seed % UInt64) ⊻ ((seed >> 64) % UInt64)
    b = Chains(
        layout, setup, arrays, work, forces, counters, key, shared_choices,
        map(m -> batched(m, layout, R), moves), map(o -> batched(o, layout, R), observables),
    )
    for c in 1:R
        initialise_paths!(chain(b, c), Float64(initial_extent))
    end
    return b
end

"""Number of chains in `b`."""
nchains(b::Chains) = length(b.counters.rng)

"""
    chain(b::Chains, c) -> System

Chain `c` of `b` as a [`System`](@ref) whose arrays are views into the storage of `b`: every
move and observable applies to it, and what it changes is changed in `b`.
"""
@inline function chain(b::Chains, c::Int)
    (; layout, setup, arrays) = b
    v = a -> chain_view(layout, a, c)
    work = Workspace(map(v, b.work)...)
    force_cache = ForceCache(map(v, b.forces)...)
    rng = PhiloxStream(b.key, UInt64(c), v(b.counters.rng))
    choices = PhiloxStream(b.key, b.shared ? UInt64(0) : OWN_CHOICES | UInt64(c), v(b.counters.choices))
    return System(
        setup.dim, setup.M, setup.β, setup.τ, setup.L, setup.λ, setup.potential, setup.interaction, setup.action,
        setup.ensemble, v(arrays.r), v(arrays.pot), v(arrays.radius), v(arrays.pairs), v(arrays.next), v(arrays.state),
        setup.seed, rng, choices, work, force_cache,
    )
end

"""The moves of chain `c` of `b`, as a tuple that `sweep!` applies to `chain(b, c)`."""
@inline chain_moves(b::Chains, c::Int) = map(m -> chain_move(m, b.layout, c), b.moves)

"""The observables of chain `c` of `b`, as a tuple that `sweep!` fills from `chain(b, c)`."""
@inline chain_observables(b::Chains, c::Int) = map(o -> chain_observable(o, b.layout, c), b.observables)

# A move or observable with one copy of its mutable state per chain (`batched`), and the copy
# of chain c (`chain_move`, `chain_observable`).

batched(c::MoveStats, layout::ChainLayout, R::Int) = MoveStats(batched(layout, zero(c.counts), R))
@inline chain_view(c::MoveStats, layout::ChainLayout, i::Int) = MoveStats(chain_view(layout, c.counts, i))

batched(m::Displace, layout::ChainLayout, R::Int) = Displace(fill(m.step[], R), m.weight, batched(m.stats, layout, R))
@inline chain_move(m::Displace, layout::ChainLayout, c::Int) =
    Displace(chain_view(layout, m.step, c), m.weight, chain_view(m.stats, layout, c))

batched(m::Reshape, layout::ChainLayout, R::Int) = Reshape(fill(m.slices[], R), m.weight, batched(m.stats, layout, R))
@inline chain_move(m::Reshape, layout::ChainLayout, c::Int) =
    Reshape(chain_view(layout, m.slices, c), m.weight, chain_view(m.stats, layout, c))

batched(m::Permute, layout::ChainLayout, R::Int) = Permute(m.slices, m.weight, batched(m.stats, layout, R))
@inline chain_move(m::Permute, layout::ChainLayout, c::Int) = Permute(m.slices, m.weight, chain_view(m.stats, layout, c))

# The accumulator of a chain starts empty, with the levels of the accumulator it is made from.
function batched(acc::BinningAccumulator, layout::ChainLayout, R::Int)
    levels = zero(acc.deviations)
    return BinningAccumulator(
        batched(layout, levels, R), batched(layout, levels, R), batched(layout, zero(acc.counts), R),
        batched(layout, levels, R), batched(layout, zero(acc.sums), R),
    )
end
@inline function chain_view(acc::BinningAccumulator, layout::ChainLayout, c::Int)
    v = a -> chain_view(layout, a, c)
    return BinningAccumulator(v(acc.deviations), v(acc.squares), v(acc.counts), v(acc.pending), v(acc.sums))
end

batched(o::ThermodynamicEnergy, layout::ChainLayout, R::Int) = ThermodynamicEnergy(batched(o.acc, layout, R))
@inline chain_observable(o::ThermodynamicEnergy, layout::ChainLayout, c::Int) = ThermodynamicEnergy(chain_view(o.acc, layout, c))

# The loop over chains. On a CPU every chain runs its sweep on a thread; a device backend adds
# a method for its arrays (KernelAbstractions extension). Either way the chain is
# `chain(b, c)` and its sweep is `sweep!`.
function sweep_chains!(::Array, b::Chains, cumulative::Tuple, steps::Int, every::Int, tune::Bool, observe::Bool)
    Threads.@threads for c in 1:nchains(b)
        observables = observe ? chain_observables(b, c) : ()
        sweep!(chain(b, c), chain_moves(b, c), cumulative, steps, observables, every, tune)
    end
    return nothing
end

"""
    thermalise!(b::Chains; steps)

Apply `steps` moves to every chain of `b`, tuning the move sizes of each chain from its own
acceptance, as [`thermalise!`](@ref) does for one system. Returns `nothing`.
"""
function thermalise!(b::Chains; steps::Integer)
    steps >= 0 || throw(ArgumentError("steps must be non-negative"))
    sweep_chains!(b.arrays.r, b, cumulative_weights(b.moves), Int(steps), typemax(Int), true, false)
    return nothing
end

"""
    measure!(b::Chains; steps, every = 10)

Apply `steps` moves with frozen move sizes to every chain of `b` and take one sample of every
observable of each chain after each `every` moves, as [`measure!`](@ref) does for one system.
Returns `nothing`; [`estimate`](@ref)`(b, i)` combines the samples of observable `i`.
"""
function measure!(b::Chains; steps::Integer, every::Integer = 10)
    steps >= 0 || throw(ArgumentError("steps must be non-negative"))
    every >= 1 || throw(ArgumentError("every must be positive"))
    sweep_chains!(b.arrays.r, b, cumulative_weights(b.moves), Int(steps), Int(every), false, true)
    return nothing
end

"""
    estimate(b::Chains, i) -> (; mean, error, effective_samples, spread_error, chains)

Observable `i` of `b` combined over its chains, each of which took the same number of
samples: the mean of the chain means, its error from the blocking errors of the chains
(√Σ errorᵢ²/R for R chains), the summed effective sample size, and the error from the spread
of the chain means, ‖mean_c - mean‖/√(R(R - 1)), an estimate that needs no blocking. The two
errors agree when every chain has reached equilibrium and has many effective samples; a
spread error well above the blocking error signals chains that have not. The storage of `b`
must be host arrays (`Adapt.adapt(Array, b)` brings device chains back).
"""
function estimate(b::Chains, i::Integer)
    o = b.observables[i]
    R = nchains(b)
    means, sq, neff = zeros(R), 0.0, 0.0
    for c in 1:R
        e = estimate(chain_observable(o, b.layout, c))
        means[c] = e.mean
        sq += e.error^2
        neff += e.effective_samples
    end
    mean = sum(means) / R
    spread = R > 1 ? sqrt(sum(abs2, means .- mean) / (R * (R - 1))) : 0.0
    return (; mean, error = sqrt(sq) / R, effective_samples = neff, spread_error = spread, chains = R)
end
