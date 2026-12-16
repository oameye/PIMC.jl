# Many independent chains of one setup, stored side by side. A chain is a `System` whose arrays
# are views into the batch's storage, its moves and observables are views into theirs, and
# `sweep!` runs on it unchanged: the physics has one implementation, and only the loop over
# chains differs between a CPU (a threaded loop, here) and a GPU (a kernel with one work-item
# per chain, in the KernelAbstractions extension). The executor `KernelEx` moves the replicas
# of a `Replicas` into a batch, runs it and moves them back. It depends on every earlier file.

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
batched(layout::ChainLayout, t::Tuple, R::Int) = map(a -> batched(layout, a, R), t)

"""The part of a batched array `A` that belongs to chain `c`: a view of one copy."""
@inline chain_view(::ChainLast, A::AbstractArray{T, N}, c::Int) where {T, N} = view(A, ntuple(_ -> Colon(), Val(N - 1))..., c)
@inline chain_view(::ChainFirst, A::AbstractArray{T, N}, c::Int) where {T, N} = view(A, c, ntuple(_ -> Colon(), Val(N - 1))...)
@inline chain_view(layout::ChainLayout, t::Tuple, c::Int) = map(a -> chain_view(layout, a, c), t)

# The stream label of the choices of chain c when it does not share them: above every chain.
const OWN_CHOICES = UInt64(1) << 63

# The fields of a struct of arrays, as a tuple, to batch and to view them one by one.
fields(x) = ntuple(i -> getfield(x, i), Val(nfields(x)))

"""
    Chains

The storage of the replicas of a [`Replicas`](@ref) side by side, built and run by
[`KernelEx`](@ref): every array of a [`System`](@ref), its workspace, its moves and its
observables with a chain index, laid out by a [`ChainLayout`](@ref). [`chain`](@ref)`(b, c)` is
chain `c` as a `System` of views. Its random numbers come from Philox4x32-10 streams
([`PhiloxStream`](@ref)) labelled by the chain index, so a chain is the same on every device
and is resumed exactly from its stored counters.

The choices that do not depend on the configuration (which move, which window, which
particle) come with `shared_choices = true` from one stream that all chains follow, so they
take the same branches side by side. Each chain then mixes the same reversible kernels in the
same order, which leaves the equilibrium distribution of every chain stationary and the
chains independent given the choices (docs/derivations.md §24). With `false` every chain
draws them from a stream of its own.
"""
struct Chains{L <: ChainLayout, S <: NamedTuple, T <: NamedTuple, W <: Tuple, F <: Tuple, CL <: CellList, K <: NamedTuple, MV <: Tuple, OB <: Tuple}
    layout::L
    setup::S          # the scalar setup shared by every chain: dim, M, β, τ, L, λ, models and seed
    arrays::T         # r, pot, radius, pairs, next, state of the System, with a chain index
    work::W           # the fields of the Workspace in their order, with a chain index
    forces::F         # the fields of the ForceCache in their order, with a chain index
    cells::CL         # the CellList, with a chain index on its arrays
    counters::K       # rng and choices: the block counters of the two streams of every chain
    key::UInt64
    shared::Bool
    moves::MV         # the moves, every mutable entry with a chain index
    observables::OB   # the observables, every accumulator with a chain index
end

abstract type DeviceTopology end

struct SingleDevice <: DeviceTopology end

struct MultiDevice{F, D} <: DeviceTopology
    activate::F
    devices::Vector{D}
end

"""
    KernelEx(backend = HostLoop(); layout = ChainFirst(), shared_choices = true, lanes_per_chain = 1)
    KernelEx(backend, activate, devices; layout = ChainFirst(), shared_choices = true, lanes_per_chain = 1)

The executor that runs the replicas of a [`Replicas`](@ref) side by side in the batch of a
[`Chains`](@ref): it moves the replicas into the batch, runs it, and moves the configurations
and tuned move sizes back, so that a later [`measure!`](@ref) or a run by another executor
continues from them. [`measure!`](@ref) pools the observables of the chains into those given,
in the order of the replicas, as for the other executors.

`backend` is a KernelAbstractions backend (`CUDABackend()`, `ROCBackend()`, `oneAPIBackend()`,
`KernelAbstractions.CPU()`, with Adapt and KernelAbstractions loaded) or the default
[`HostLoop`](@ref), which runs the same batch on the threads of the host. Passing `activate`
(such as `CUDA.device!` or `AMDGPU.device!`) and a non-empty collection `devices` shards the
replicas evenly across those devices on separate tasks, calling `activate(d)` on each task
before launching its batch, and pools the observables in shard order.

`lanes_per_chain` sets how many work-items cooperate on each chain on a KernelAbstractions
backend (a power of two in `1..64`, default `1` for one work-item per chain). Values greater
than `1` launch one workgroup of `lanes_per_chain` lanes per chain, splitting the inner
particle and pair-action loops across lanes and reducing in workgroup local memory.

The replicas may hold a [`Canonical`](@ref) or [`GrandCanonical`](@ref) system, the canonical
and worm moves ([`Displace`](@ref), [`Reshape`](@ref), [`Permute`](@ref), [`OpenClose`](@ref),
[`AdvanceRecede`](@ref) and [`Swap`](@ref)), and any built-in observable;
anything else throws an `ArgumentError`. The streams are [`PhiloxStream`](@ref)s, so the results agree with those of
the other executors within statistics, not to the bit, and are the same on every backend.
`layout` and `shared_choices` are as for [`Chains`](@ref).
"""
struct KernelEx{B, L <: ChainLayout, T <: DeviceTopology} <: AbstractExecutor
    backend::B
    layout::L
    shared_choices::Bool
    lanes_per_chain::Int
    topology::T
end
function check_lanes_per_chain(lanes_per_chain::Integer)
    W = Int(lanes_per_chain)
    (1 <= W <= 64 && ispow2(W)) || throw(ArgumentError("lanes_per_chain must be a power of two in 1..64, got $W"))
    return W
end
KernelEx(backend = HostLoop(); layout::ChainLayout = ChainFirst(), shared_choices::Bool = true, lanes_per_chain::Integer = 1) =
    KernelEx(backend, layout, shared_choices, check_lanes_per_chain(lanes_per_chain), SingleDevice())

function KernelEx(backend, activate::F, devices; layout::ChainLayout = ChainFirst(), shared_choices::Bool = true, lanes_per_chain::Integer = 1) where {F}
    devs = collect(devices)
    isempty(devs) && throw(ArgumentError("KernelEx needs at least one device"))
    return KernelEx(backend, layout, shared_choices, check_lanes_per_chain(lanes_per_chain), MultiDevice(activate, devs))
end

"""The backend of a [`KernelEx`](@ref) that runs the batch on the threads of the host."""
struct HostLoop end

# The replicas are made on the host, one after the other.
foreach_replica(f::F, ::KernelEx, count::Int) where {F} = foreach_replica(f, SerialEx(), count)

missing_extension(::KernelEx) =
    ArgumentError("load Adapt and KernelAbstractions to use KernelEx with a device backend")

# A backend moves the batch to its device and back; the host loop keeps it where it is.
to_device(::KernelEx{HostLoop, <:ChainLayout, SingleDevice}, b::Chains) = b
to_host(::KernelEx{HostLoop, <:ChainLayout, SingleDevice}, b::Chains) = b
to_device(ex::KernelEx{<:Any, <:ChainLayout, <:MultiDevice}, ::Any) =
    throw(unsupported_executor("Single-device batch transfer", ex))
to_host(ex::KernelEx{<:Any, <:ChainLayout, <:MultiDevice}, ::Any) =
    throw(unsupported_executor("Single-device batch transfer", ex))
to_device(ex::KernelEx, ::Any) = throw(missing_extension(ex))
to_host(ex::KernelEx, ::Any) = throw(missing_extension(ex))

# The batch of the replicas `r`, each chain starting from its replica's configuration, with
# empty observables like `observables`. The key of the streams is drawn from the generator of the
# first replica, so that a second call starts new streams.
function Chains(r::Replicas, observables::Tuple, executor::KernelEx)
    s = first(r.systems)
    R, layout, n = length(r), executor.layout, capacity(s)
    setup = (; s.dim, s.M, s.β, s.τ, s.L, s.λ, s.potential, s.interaction, s.action, s.ensemble)
    arrays = map(
        a -> batched(layout, a, R),
        (;
            r = zero(s.r), pot = zero(s.pot), radius = zero(s.radius), pairs = zero(s.pairs),
            next = collect(1:n), prev = collect(1:n), state = zeros(Int, STATE_ENTRIES),
        ),
    )
    coupled = coupled_forces(s)
    work = map(a -> batched(layout, a, R), fields(Workspace(s.dim, s.M, n, pair_cached(s), has_bead_terms(s.interaction), coupled)))
    forces = map(a -> batched(layout, a, R), fields(ForceCache(s.dim, s.M, n, coupled)))
    cells = batched(s.cells, layout, R)
    counters = (rng = zeros(UInt64, R), choices = zeros(UInt64, R))
    batched_moves = map(m -> batched(m, layout, R), first(r.moves))
    b = Chains(
        layout, setup, arrays, work, forces, cells, counters, rand(s.rng, UInt64), executor.shared_choices,
        batched_moves, map(o -> batched(o, layout, R, batched_moves), observables),
    )
    for c in 1:R
        copy_configuration!(chain(b, c), r.systems[c])
        foreach(copy_move!, chain_moves(b, c), r.moves[c])
    end
    return b
end

# The tuned size and the statistics of the move `src` in `dst`.
function copy_move!(dst::Displace, src::Displace)
    dst.step[] = src.step[]
    copyto!(dst.stats.counts, src.stats.counts)
    return dst
end
function copy_move!(dst::MultiTryDisplace, src::MultiTryDisplace)
    dst.step[] = src.step[]
    copyto!(dst.stats.counts, src.stats.counts)
    return dst
end
copy_move!(dst::EventChainDisplace, src::EventChainDisplace) = (copyto!(dst.stats.counts, src.stats.counts); dst)
function copy_move!(dst::Reshape, src::Reshape)
    dst.slices[] = src.slices[]
    copyto!(dst.stats.counts, src.stats.counts)
    return dst
end
copy_move!(dst::Permute, src::Permute) = (copyto!(dst.stats.counts, src.stats.counts); dst)
function copy_move!(dst::OpenClose, src::OpenClose)
    copyto!(dst.weights, src.weights)
    copyto!(dst.ledger.tallies, src.ledger.tallies)
    copyto!(dst.ledger.cycle, src.ledger.cycle)
    copyto!(dst.ledger.state, src.ledger.state)
    dst.tuned[] = src.tuned[]
    copyto!(dst.stats.counts, src.stats.counts)
    return dst
end
copy_move!(dst::AdvanceRecede, src::AdvanceRecede) = (copyto!(dst.stats.counts, src.stats.counts); dst)
copy_move!(dst::Swap, src::Swap) = (copyto!(dst.stats.counts, src.stats.counts); dst)

is_batchable_move(m) =
    m isa Displace || m isa MultiTryDisplace || m isa EventChainDisplace || m isa Reshape || m isa Permute ||
    m isa OpenClose || m isa AdvanceRecede || m isa Swap

is_batchable_target(t) = t isa ObservableTag || t isa CentroidVirialTarget

is_batchable_observable(o) =
    o isa ThermodynamicEnergy || o isa VirialEnergy || o isa CentroidVirialEnergy || o isa Density || o isa PairDistance || o isa PairCorrelation ||
    o isa PermutationCycles || o isa WindingNumber || o isa WindingSuperfluidFraction ||
    o isa RotationalSuperfluidFraction || o isa ParticleNumber || o isa Compressibility ||
    o isa CondensateFraction || o isa OneBodyDensityMatrix || o isa GreensFunction ||
    o isa DensityITCF || o isa StructureFactor || o isa RegionDensityMatrix ||
    o isa FreeEnergyDerivative || (o isa ParameterDerivative && is_batchable_target(o.target))

is_gpu_adaptable_observable(o) = is_batchable_observable(o)
is_gpu_adaptable_observable(o::RegionDensityMatrix) = o.regions isa Cells
is_gpu_adaptable_observable(o::ParameterDerivative) = is_batchable_target(o.target)

function check_gpu_observables(observables::Tuple, backend)
    backend isa HostLoop && return nothing
    all(is_gpu_adaptable_observable, observables) ||
        throw(ArgumentError("RegionDensityMatrix with OscillatorBasis or Shell regions is only supported on HostLoop; use Cells on GPU backends"))
    return nothing
end

# What a batch holds: canonical or grand-canonical systems, the built-in moves, and batchable observables.
function check_batchable(r::Replicas, observables::Tuple)
    all(is_batchable_move, first(r.moves)) ||
        throw(ArgumentError("a batch applies Displace, MultiTryDisplace, EventChainDisplace, Reshape, Permute, OpenClose, AdvanceRecede and Swap only"))
    all(is_batchable_observable, observables) ||
        throw(ArgumentError("a batch does not support this observable"))
    return nothing
end

"""Number of chains in `b`."""
nchains(b::Chains) = length(b.counters.rng)

# The same batch with `observables = ()`: lets move and observe kernels compile independently
# without passing unrelated observable buffers in kernel arguments.
@inline without_observables(b::Chains) =
    Chains(b.layout, b.setup, b.arrays, b.work, b.forces, b.cells, b.counters, b.key, b.shared, b.moves, ())

@inline chain_scalar(x::Float64, ::Int) = x
@inline chain_scalar(x::AbstractVector{Float64}, c::Int) = x[c]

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
    cells = chain_view(b.cells, layout, c)
    rng = PhiloxStream(b.key, UInt64(c), v(b.counters.rng))
    choices = PhiloxStream(b.key, b.shared ? UInt64(0) : OWN_CHOICES | UInt64(c), v(b.counters.choices))
    return System(
        setup.dim, setup.M, chain_scalar(setup.β, c), chain_scalar(setup.τ, c), setup.L, setup.λ,
        setup.potential, setup.interaction, setup.action, setup.ensemble,
        v(arrays.r), v(arrays.pot), v(arrays.radius), v(arrays.pairs), v(arrays.next), v(arrays.prev), v(arrays.state),
        (UInt64(0), UInt64(0)), rng, choices, NoProbe(), work, force_cache, cells,
    )
end

"""The moves of chain `c` of `b`, as a tuple that `sweep!` applies to `chain(b, c)`."""
@inline chain_moves(b::Chains, c::Int) = map(m -> chain_move(m, b.layout, c), b.moves)

"""The observables of chain `c` of `b`, as a tuple that `sweep!` fills from `chain(b, c)`."""
@inline chain_observables(b::Chains, c::Int) = map(o -> chain_observable(o, b.layout, c), b.observables)

# A move, cell list or observable with one copy of its mutable state per chain (`batched`),
# and the copy of chain c (`chain_view`, `chain_move`, `chain_observable`).

function batched(cl::CellList, layout::ChainLayout, R::Int)
    return CellList(
        cl.ncells, cl.inv_cell,
        batched(layout, zero(cl.head), R),
        batched(layout, zero(cl.prev), R),
        batched(layout, zero(cl.next), R),
        batched(layout, zero(cl.cell), R),
        batched(layout, cl.max_radius, R),
    )
end
@inline function chain_view(cl::CellList, layout::ChainLayout, c::Int)
    v = a -> chain_view(layout, a, c)
    return CellList(cl.ncells, cl.inv_cell, v(cl.head), v(cl.prev), v(cl.next), v(cl.cell), v(cl.max_radius))
end

batched(c::MoveStats, layout::ChainLayout, R::Int) = MoveStats(batched(layout, zero(c.counts), R))
@inline chain_view(c::MoveStats, layout::ChainLayout, i::Int) = MoveStats(chain_view(layout, c.counts, i))

batched(m::Displace, layout::ChainLayout, R::Int) = Displace(fill(m.step[], R), m.weight, batched(m.stats, layout, R))
@inline chain_move(m::Displace, layout::ChainLayout, c::Int) =
    Displace(chain_view(layout, m.step, c), m.weight, chain_view(m.stats, layout, c))

batched(m::MultiTryDisplace, layout::ChainLayout, R::Int) =
    MultiTryDisplace(fill(m.step[], R), m.trials, m.weight, batched(m.stats, layout, R))
@inline chain_move(m::MultiTryDisplace, layout::ChainLayout, c::Int) =
    MultiTryDisplace(chain_view(layout, m.step, c), m.trials, m.weight, chain_view(m.stats, layout, c))

batched(m::EventChainDisplace, layout::ChainLayout, R::Int) =
    EventChainDisplace(m.chain_length, m.weight, batched(m.stats, layout, R))
@inline chain_move(m::EventChainDisplace, layout::ChainLayout, c::Int) =
    EventChainDisplace(m.chain_length, m.weight, chain_view(m.stats, layout, c))

batched(m::Reshape, layout::ChainLayout, R::Int) =
    Reshape(fill(m.slices[], R), m.weight, m.target_low, m.target_high, m.scale, batched(m.stats, layout, R))
@inline chain_move(m::Reshape, layout::ChainLayout, c::Int) =
    Reshape(chain_view(layout, m.slices, c), m.weight, m.target_low, m.target_high, m.scale, chain_view(m.stats, layout, c))

batched(m::Permute, layout::ChainLayout, R::Int) = Permute(m.slices, m.weight, batched(m.stats, layout, R))
@inline chain_move(m::Permute, layout::ChainLayout, c::Int) = Permute(m.slices, m.weight, chain_view(m.stats, layout, c))

function batched(l::SectorLedger, layout::ChainLayout, R::Int)
    return SectorLedger(
        batched(layout, copy(l.tallies), R),
        batched(layout, copy(l.cycle), R),
        batched(layout, copy(l.state), R),
    )
end
@inline function chain_view(l::SectorLedger, layout::ChainLayout, c::Int)
    v = a -> chain_view(layout, a, c)
    return SectorLedger(v(l.tallies), v(l.cycle), v(l.state))
end

function batched(m::OpenClose, layout::ChainLayout, R::Int)
    return OpenClose(
        m.slices, batched(layout, copy(m.weights), R), batched(m.ledger, layout, R),
        fill(m.tuned[], R), m.weight, batched(m.stats, layout, R),
    )
end
@inline function chain_move(m::OpenClose, layout::ChainLayout, c::Int)
    v = a -> chain_view(layout, a, c)
    return OpenClose(m.slices, v(m.weights), chain_view(m.ledger, layout, c), v(m.tuned), m.weight, chain_view(m.stats, layout, c))
end

batched(m::AdvanceRecede, layout::ChainLayout, R::Int) = AdvanceRecede(m.slices, m.weight, batched(m.stats, layout, R))
@inline chain_move(m::AdvanceRecede, layout::ChainLayout, c::Int) = AdvanceRecede(m.slices, m.weight, chain_view(m.stats, layout, c))

batched(m::Swap, layout::ChainLayout, R::Int) = Swap(m.slices, m.weight, batched(m.stats, layout, R))
@inline chain_move(m::Swap, layout::ChainLayout, c::Int) = Swap(m.slices, m.weight, chain_view(m.stats, layout, c))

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

function batched(acc::RatioAccumulator, layout::ChainLayout, R::Int)
    return RatioAccumulator(batched(acc.numerator, layout, R), batched(acc.denominator, layout, R), batched(acc.sum, layout, R))
end
@inline function chain_view(acc::RatioAccumulator, layout::ChainLayout, c::Int)
    return RatioAccumulator(chain_view(acc.numerator, layout, c), chain_view(acc.denominator, layout, c), chain_view(acc.sum, layout, c))
end

function batched(acc::HistogramAccumulator, layout::ChainLayout, R::Int)
    return HistogramAccumulator(
        batched(layout, zero(acc.numerators), R),
        batched(layout, zero(acc.denominators), R),
        batched(layout, [1, 0, 0, 0], R),
    )
end
@inline function chain_view(acc::HistogramAccumulator, layout::ChainLayout, c::Int)
    v = a -> chain_view(layout, a, c)
    return HistogramAccumulator(v(acc.numerators), v(acc.denominators), v(acc.state))
end

batched(p::GlobalWinding, ::ChainLayout, ::Int) = p
@inline chain_view(p::GlobalWinding, ::ChainLayout, ::Int) = p

function batched(p::LocalWinding, layout::ChainLayout, R::Int)
    return LocalWinding(
        p.nbins, p.L, batched(p.profile, layout, R),
        batched(layout, zero(p.mean), R), batched(layout, zero(p.first), R),
        batched(layout, zero(p.spread), R), batched(layout, zero(p.bin), R),
    )
end
@inline function chain_view(p::LocalWinding, layout::ChainLayout, c::Int)
    v = a -> chain_view(layout, a, c)
    return LocalWinding(p.nbins, p.L, chain_view(p.profile, layout, c), v(p.mean), v(p.first), v(p.spread), v(p.bin))
end

batched(o::ThermodynamicEnergy, layout::ChainLayout, R::Int) = ThermodynamicEnergy(batched(o.acc, layout, R))
@inline chain_observable(o::ThermodynamicEnergy, layout::ChainLayout, c::Int) = ThermodynamicEnergy(chain_view(o.acc, layout, c))

batched(o::VirialEnergy, layout::ChainLayout, R::Int) = VirialEnergy(batched(o.acc, layout, R))
@inline chain_observable(o::VirialEnergy, layout::ChainLayout, c::Int) = VirialEnergy(chain_view(o.acc, layout, c))

function batched(o::CentroidVirialEnergy, layout::ChainLayout, R::Int)
    return CentroidVirialEnergy(
        batched(o.acc, layout, R),
        batched(layout, zero(o.visited), R), batched(layout, zero(o.delta), R),
        batched(layout, zero(o.pos), R), batched(layout, zero(o.mean_u), R),
        o.window,
    )
end
@inline function chain_observable(o::CentroidVirialEnergy, layout::ChainLayout, c::Int)
    v = a -> chain_view(layout, a, c)
    return CentroidVirialEnergy(chain_view(o.acc, layout, c), v(o.visited), v(o.delta), v(o.pos), v(o.mean_u), o.window)
end

batched(o::Density, layout::ChainLayout, R::Int) = Density(o.nbins, o.dim, o.L, o.M, batched(o.acc, layout, R))
@inline chain_observable(o::Density, layout::ChainLayout, c::Int) = Density(o.nbins, o.dim, o.L, o.M, chain_view(o.acc, layout, c))

batched(o::PairDistance, layout::ChainLayout, R::Int) = PairDistance(o.rmax, batched(o.profile, layout, R), batched(o.acc, layout, R))
@inline chain_observable(o::PairDistance, layout::ChainLayout, c::Int) = PairDistance(o.rmax, chain_view(o.profile, layout, c), chain_view(o.acc, layout, c))

batched(o::PairCorrelation, layout::ChainLayout, R::Int) = PairCorrelation(o.rmax, o.dim, o.L, batched(o.profile, layout, R))
@inline chain_observable(o::PairCorrelation, layout::ChainLayout, c::Int) = PairCorrelation(o.rmax, o.dim, o.L, chain_view(o.profile, layout, c))

batched(o::PermutationCycles, layout::ChainLayout, R::Int) =
    PermutationCycles(batched(o.profile, layout, R), batched(o.acc, layout, R), batched(layout, zero(o.visited), R))
@inline chain_observable(o::PermutationCycles, layout::ChainLayout, c::Int) =
    PermutationCycles(chain_view(o.profile, layout, c), chain_view(o.acc, layout, c), chain_view(layout, o.visited, c))

function batched(o::WindingNumber, layout::ChainLayout, R::Int)
    return WindingNumber(
        o.wmax, batched(o.profile, layout, R),
        batched(layout, zero(o.total), R), batched(layout, zero(o.work), R), batched(layout, zero(o.scratch), R),
        batched(o.acc, layout, R),
    )
end
@inline function chain_observable(o::WindingNumber, layout::ChainLayout, c::Int)
    v = a -> chain_view(layout, a, c)
    return WindingNumber(o.wmax, chain_view(o.profile, layout, c), v(o.total), v(o.work), v(o.scratch), chain_view(o.acc, layout, c))
end

batched(o::WindingSuperfluidFraction, layout::ChainLayout, R::Int) =
    WindingSuperfluidFraction(batched(layout, zero(o.total), R), batched(o.profile, layout, R), batched(o.acc, layout, R))
@inline chain_observable(o::WindingSuperfluidFraction, layout::ChainLayout, c::Int) =
    WindingSuperfluidFraction(chain_view(layout, o.total, c), chain_view(o.profile, layout, c), chain_view(o.acc, layout, c))

batched(o::RotationalSuperfluidFraction, layout::ChainLayout, R::Int) =
    RotationalSuperfluidFraction(o.rmax, batched(o.profile, layout, R), batched(o.acc, layout, R))
@inline chain_observable(o::RotationalSuperfluidFraction, layout::ChainLayout, c::Int) =
    RotationalSuperfluidFraction(o.rmax, chain_view(o.profile, layout, c), chain_view(o.acc, layout, c))

batched(o::ParticleNumber, layout::ChainLayout, R::Int) = ParticleNumber(batched(o.profile, layout, R), batched(o.acc, layout, R))
@inline chain_observable(o::ParticleNumber, layout::ChainLayout, c::Int) = ParticleNumber(chain_view(o.profile, layout, c), chain_view(o.acc, layout, c))

batched(o::Compressibility, layout::ChainLayout, R::Int) = Compressibility(o.βV, batched(o.moments, layout, R))
@inline chain_observable(o::Compressibility, layout::ChainLayout, c::Int) = Compressibility(o.βV, chain_view(o.moments, layout, c))

batched(o::FreeEnergyDerivative, layout::ChainLayout, R::Int) = FreeEnergyDerivative(o.parameter, batched(o.acc, layout, R))
@inline chain_observable(o::FreeEnergyDerivative, layout::ChainLayout, c::Int) = FreeEnergyDerivative(o.parameter, chain_view(o.acc, layout, c))

batched(o, layout::ChainLayout, R::Int, ::Tuple) = batched(o, layout, R)

batched_target(t::ObservableTag, ::ChainLayout, ::Int) = t
@inline chain_target(t::ObservableTag, ::ChainLayout, ::Int) = t

function batched_target(t::CentroidVirialTarget, layout::ChainLayout, R::Int)
    return CentroidVirialTarget(
        batched(layout, zero(t.visited), R), batched(layout, zero(t.delta), R),
        batched(layout, zero(t.pos), R), batched(layout, zero(t.mean_u), R),
        t.window,
    )
end
@inline function chain_target(t::CentroidVirialTarget, layout::ChainLayout, c::Int)
    v = a -> chain_view(layout, a, c)
    return CentroidVirialTarget(v(t.visited), v(t.delta), v(t.pos), v(t.mean_u), t.window)
end

batched(o::ParameterDerivative, layout::ChainLayout, R::Int, ::Tuple) =
    ParameterDerivative(o.parameter, batched_target(o.target, layout, R), batched(o.moments, layout, R))
@inline chain_observable(o::ParameterDerivative, layout::ChainLayout, c::Int) =
    ParameterDerivative(o.parameter, chain_target(o.target, layout, c), chain_view(o.moments, layout, c))

function batched(c::EndCandidates, layout::ChainLayout, R::Int)
    return EndCandidates(
        batched(layout, zero(c.heads), R), batched(layout, zero(c.tails), R),
        batched(layout, zero(c.a), R), batched(layout, zero(c.b), R),
    )
end
@inline function chain_view(e::EndCandidates, layout::ChainLayout, c::Int)
    v = a -> chain_view(layout, a, c)
    return EndCandidates(v(e.heads), v(e.tails), v(e.a), v(e.b))
end

batched(o::CondensateFraction, layout::ChainLayout, R::Int, moves::Tuple) =
    CondensateFraction(worm_move(moves), batched(o.acc, layout, R))
@inline chain_observable(o::CondensateFraction, layout::ChainLayout, c::Int) =
    CondensateFraction(chain_move(o.worm, layout, c), chain_view(o.acc, layout, c))

batched(o::OneBodyDensityMatrix, layout::ChainLayout, R::Int, moves::Tuple) =
    OneBodyDensityMatrix(worm_move(moves), o.dim, o.L, o.rmax, batched(o.ends, layout, R), batched(o.profile, layout, R))
@inline chain_observable(o::OneBodyDensityMatrix, layout::ChainLayout, c::Int) =
    OneBodyDensityMatrix(chain_move(o.worm, layout, c), o.dim, o.L, o.rmax, chain_view(o.ends, layout, c), chain_view(o.profile, layout, c))

function batched(o::GreensFunction{S}, layout::ChainLayout, R::Int, moves::Tuple) where {S}
    return GreensFunction{S}(
        worm_move(moves), o.τ, o.L, o.volume,
        o.vectors, o.row, o.multiplicity, o.k,
        batched(o.ends, layout, R),
        batched(layout, zero(o.head_waves), R),
        batched(layout, zero(o.tail_waves), R),
        batched(layout, zero(o.terms), R),
        batched(o.profile, layout, R),
    )
end
@inline function chain_observable(o::GreensFunction{S}, layout::ChainLayout, c::Int) where {S}
    v = a -> chain_view(layout, a, c)
    return GreensFunction{S}(
        chain_move(o.worm, layout, c), o.τ, o.L, o.volume,
        o.vectors, o.row, o.multiplicity, o.k,
        chain_view(o.ends, layout, c),
        v(o.head_waves), v(o.tail_waves), v(o.terms),
        chain_view(o.profile, layout, c),
    )
end

function batched(o::DensityITCF{S}, layout::ChainLayout, R::Int) where {S}
    return DensityITCF{S}(
        o.M, o.τ, o.L,
        o.vectors, o.row, o.multiplicity, o.q,
        batched(layout, zero(o.waves), R),
        batched(layout, zero(o.rho), R),
        batched(layout, zero(o.terms), R),
        batched(o.profile, layout, R),
    )
end
@inline function chain_observable(o::DensityITCF{S}, layout::ChainLayout, c::Int) where {S}
    v = a -> chain_view(layout, a, c)
    return DensityITCF{S}(
        o.M, o.τ, o.L,
        o.vectors, o.row, o.multiplicity, o.q,
        v(o.waves), v(o.rho), v(o.terms),
        chain_view(o.profile, layout, c),
    )
end

function batched(o::StructureFactor{S}, layout::ChainLayout, R::Int) where {S}
    return StructureFactor{S}(
        o.L, o.M,
        o.vectors, o.row, o.multiplicity, o.q,
        o.partner, batched(layout, zero(o.modes), R), batched(layout, zero(o.waves), R),
        batched(o.profile, layout, R),
    )
end
@inline function chain_observable(o::StructureFactor{S}, layout::ChainLayout, c::Int) where {S}
    v = a -> chain_view(layout, a, c)
    return StructureFactor{S}(
        o.L, o.M,
        o.vectors, o.row, o.multiplicity, o.q,
        o.partner, v(o.modes), v(o.waves),
        chain_view(o.profile, layout, c),
    )
end

batched(r::Cells, ::ChainLayout, ::Int) = r
@inline chain_view(r::Cells, ::ChainLayout, ::Int) = r

batched(r::AbstractVector{<:Shell}, ::ChainLayout, ::Int) = r
@inline chain_view(r::AbstractVector{<:Shell}, ::ChainLayout, ::Int) = r

function batched(p::PreparedOscillator, layout::ChainLayout, R::Int)
    return PreparedOscillator(
        p.basis, p.overlap,
        batched(layout, zero(p.axis), R),
        batched(layout, zero(p.values), R),
        batched(layout, zero(p.head), R),
        batched(layout, zero(p.tail), R),
    )
end
@inline function chain_view(p::PreparedOscillator, layout::ChainLayout, c::Int)
    v = a -> chain_view(layout, a, c)
    return PreparedOscillator(p.basis, p.overlap, v(p.axis), v(p.values), v(p.head), v(p.tail))
end

function batched(o::RegionDensityMatrix, layout::ChainLayout, R::Int, moves::Tuple)
    return RegionDensityMatrix(
        worm_move(moves), o.dim, o.L, batched(o.regions, layout, R), o.scale,
        batched(o.ends, layout, R), batched(o.matrix, layout, R),
    )
end
@inline function chain_observable(o::RegionDensityMatrix, layout::ChainLayout, c::Int)
    return RegionDensityMatrix(
        chain_move(o.worm, layout, c), o.dim, o.L, chain_view(o.regions, layout, c), o.scale,
        chain_view(o.ends, layout, c), chain_view(o.matrix, layout, c),
    )
end

# The loop over chains. On `HostLoop` every chain runs its sweep on a thread; a KernelAbstractions
# backend adds a method for `KernelEx{<:Backend, <:ChainLayout, SingleDevice}` (in PIMCKernelAbstractionsExt).
# Either way the chain is `chain(b, c)` and its sweep is `sweep!`.
function sweep_chains!(::KernelEx{HostLoop, <:ChainLayout, SingleDevice}, b::Chains, cumulative::Tuple, steps::Int, every::Int, tune::Bool, observe::Bool)
    Threads.@threads for c in 1:nchains(b)
        observables = observe ? chain_observables(b, c) : ()
        sweep!(chain(b, c), chain_moves(b, c), cumulative, steps, observables, every, tune)
    end
    return nothing
end
sweep_chains!(ex::KernelEx, ::Chains, ::Tuple, ::Int, ::Int, ::Bool, ::Bool) = throw(missing_extension(ex))

# The batch of `r` with `observables`, run for `steps` moves, and the replicas it came from
# written back; returns the batch on the host.
function run_batch!(r::Replicas, observables::Tuple, executor::KernelEx{<:Any, <:ChainLayout, SingleDevice}, steps::Int, every::Int, tune::Bool)
    check_batchable(r, observables)
    check_gpu_observables(observables, executor.backend)
    if tune
        foreach(resume_all!, r.moves)
    else
        foreach(check_tuned_all, r.moves)
    end
    b = to_device(executor, Chains(r, observables, executor))
    sweep_chains!(executor, b, cumulative_weights(b.moves), steps, every, tune, !isempty(observables))
    h = to_host(executor, b)
    for c in 1:length(r)
        copy_configuration!(r.systems[c], chain(h, c))
        foreach(copy_move!, r.moves[c], chain_moves(h, c))
        tune && settle_all!(r.moves[c])
    end
    return h
end

thermalise_replicas!(r::Replicas, steps::Int, executor::KernelEx{<:Any, <:ChainLayout, SingleDevice}) =
    (run_batch!(r, (), executor, steps, typemax(Int), true); nothing)

function measure_replicas!(r::Replicas, observables::Tuple, steps::Int, every::Int, executor::KernelEx{<:Any, <:ChainLayout, SingleDevice})
    h = run_batch!(r, observables, executor, steps, every, false)
    for c in 1:length(r)
        pool!(observables, chain_observables(h, c))
    end
    return nothing
end

measure_replicas!(r::Replicas, observables::NamedTuple, steps::Int, every::Int, executor::KernelEx) =
    measure_replicas!(r, values(observables), steps, every, executor)

# Partition `1:R` into `k` contiguous non-empty ranges (differing in length by at most 1).
function shard_range(R::Int, nshards::Int, k::Int)
    q, rem = divrem(R, nshards)
    lo = (k - 1) * q + min(k - 1, rem) + 1
    hi = lo + q + (k <= rem ? 1 : 0) - 1
    return lo:hi
end

function thermalise_replicas!(r::Replicas, steps::Int, executor::KernelEx{<:Any, <:ChainLayout, <:MultiDevice})
    check_batchable(r, ())
    (; activate, devices) = executor.topology
    nshards = min(length(devices), length(r))
    single = KernelEx(executor.backend; layout = executor.layout, shared_choices = executor.shared_choices, lanes_per_chain = executor.lanes_per_chain)
    tasks = map(1:nshards) do k
        range = shard_range(length(r), nshards, k)
        dev = devices[k]
        Threads.@spawn begin
            activate(dev)
            sub = Replicas(r.systems[range], r.moves[range])
            thermalise_replicas!(sub, steps, single)
        end
    end
    foreach(fetch, tasks)
    return nothing
end

function measure_replicas!(r::Replicas, observables::Tuple, steps::Int, every::Int, executor::KernelEx{<:Any, <:ChainLayout, <:MultiDevice})
    check_batchable(r, observables)
    check_gpu_observables(observables, executor.backend)
    (; activate, devices) = executor.topology
    nshards = min(length(devices), length(r))
    single = KernelEx(executor.backend; layout = executor.layout, shared_choices = executor.shared_choices, lanes_per_chain = executor.lanes_per_chain)
    tasks = map(1:nshards) do k
        range = shard_range(length(r), nshards, k)
        dev = devices[k]
        Threads.@spawn begin
            activate(dev)
            sub = Replicas(r.systems[range], r.moves[range])
            local_obs = fresh(observables, first(sub.moves))
            measure_replicas!(sub, local_obs, steps, every, single)
            local_obs
        end
    end
    for t in tasks
        pool!(observables, fetch(t))
    end
    return nothing
end
