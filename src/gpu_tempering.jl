# GPU-resident batched non-reversible parallel tempering (DEO, Syed et al. 2022) on KernelEx.
# Runs L independent tempering ladders of K inverse temperatures side by side in one Chains
# batch of R = L * K chains, with per-chain β and τ arrays and device-side DEO swap kernels
# so that thermalise! and measure! perform zero host-device transfers during a run
# (docs/architecture/decisions/0092-gpu-tempering.md).

"""
Device-resident swap and round-trip state for a [`TemperingBatch`](@ref), adapted alongside
its [`Chains`](@ref) storage so that DEO swaps execute in place on the device with zero
host-device transfers during a run.
"""
struct TemperingState{U <: AbstractMatrix{UInt64}, I2 <: AbstractMatrix{Int}, I1 <: AbstractVector{Int}}
    K::Int               # inverse temperatures per ladder
    L::Int               # independent ladders run side by side
    swap_key::UInt64     # Philox key for per-pair swap streams
    swap_counters::U     # (K - 1) × L: Philox block counter per adjacent pair
    swap_accepted::I2    # (K - 1) × L: accepted swaps per adjacent pair
    swap_attempts::I2    # (K - 1) × L: attempted swaps per adjacent pair
    direction::I2        # K × L: +1 (up from slot 1), -1 (down from slot K), 0 (unmarked)
    trips::I1            # L: completed round trips (1 -> K -> 1) per ladder
end

to_device(::KernelEx{HostLoop}, ts::TemperingState) = ts
to_host(::KernelEx{HostLoop}, ts::TemperingState) = ts

"""
    TemperingBatch(s::System, moves::Tuple, betas::AbstractVector{<:Real};
                   ladders = 1, executor = KernelEx(HostLoop()))

`ladders` independent non-reversible parallel tempering (DEO) ladders of `K = length(betas)`
inverse temperatures side by side, holding `R = ladders * K` canonical chains in total. Chain
`c = (l - 1) * K + k` belongs to ladder `l` at inverse temperature `betas[k]` and imaginary
time step `τ = betas[k] / nslices(s)`.

Each chain starts from the configuration of `s` with its caches recomputed at its own time
step and its generator seeded by [`replica_seed`](@ref)`(rng_seed(s), c)`; `s` and `moves`
are not modified and share nothing mutable with the batch.

[`thermalise!`](@ref) and [`measure!`](@ref) move the batch to the device of a
[`KernelEx`](@ref) executor once, alternate Monte Carlo sweeps and deterministic even-odd
(DEO) adjacent-pair swaps entirely on the device with zero host-device transfers during the
run, and write the updated configurations, tuned move sizes and swap statistics back to the
host. Read swap acceptance rates with [`swap_rates`](@ref) and completed round trips with
[`round_trips`](@ref).

Requires a canonical system in `Sector.Z`, canonical moves ([`Displace`](@ref),
[`Reshape`](@ref), [`Permute`](@ref)), an interaction valid at every time step `betas[k] / M`,
at least two positive finite inverse temperatures, and `ladders >= 1`; throws an
`ArgumentError` otherwise.
"""
mutable struct TemperingBatch{S <: System, M <: Tuple}
    const systems::Vector{S}
    const moves::Vector{M}
    const betas::Vector{Float64}
    const ladders::Int
    const swap_key::UInt64
    const swap_counters::Matrix{UInt64}
    const swap_accepted::Matrix{Int}
    const swap_attempts::Matrix{Int}
    const direction::Matrix{Int}
    const trips::Vector{Int}
    parity::Int
end

function reseeded_at_beta(s::System, β::Float64, seed::Int128)
    τ = β / s.M
    rng = Xoshiro(seed)
    copy_s = System(
        s.dim, s.M, β, τ, s.L, s.λ, s.potential, s.interaction, s.action, own(s.ensemble),
        duplicate(s.r), zero(s.pot), duplicate(s.radius), zero(s.pairs), duplicate(s.next), duplicate(s.prev), duplicate(s.state),
        seed_words(seed), rng, rng, BinningAccumulator(), duplicate(s.work), ForceCache(s.dim, s.M, capacity(s), coupled_forces(s)),
        CellList(s.dim, s.L, capacity(s), pruned(s), interaction_range(s.interaction), s.λ, β),
    )
    refresh_swapped_caches!(copy_s)
    return copy_s
end

function check_tempering_setup(s::System, moves::Tuple, beta_vec::Vector{Float64}, L::Int)
    K = length(beta_vec)
    K >= 2 || throw(ArgumentError("tempering needs at least two inverse temperatures, got $K"))
    L >= 1 || throw(ArgumentError("ladders must be positive, got $L"))
    s.ensemble isa Canonical || throw(ArgumentError("a tempering batch holds canonical systems only"))
    worm_open(s) && throw(ArgumentError("a tempering batch requires closed configurations (Sector.Z)"))
    cumulative_weights(moves)
    all(m -> m isa Displace || m isa Reshape || m isa Permute, moves) ||
        throw(ArgumentError("a tempering batch applies Displace, Reshape and Permute only"))
    check_sector(s, moves)
    for β in beta_vec
        0 < β < Inf || throw(ArgumentError("all inverse temperatures must be positive and finite, got $β"))
        (MAX_IMAGES * s.L)^2 >= 4 * IMAGES_VANISH * s.λ * β ||
            throw(ArgumentError("the box side L = $(s.L) is too small for β = $β"))
        τ = β / s.M
        prepare_interaction(s.interaction, s.dim, τ, s.λ, s.L)
        check_pair_box(s.interaction, s.dim, s.L, τ, s.λ)
    end
    return nothing
end

function TemperingBatch(
        s::System, moves::Tuple, betas::AbstractVector{<:Real};
        ladders::Integer = 1, executor::KernelEx = KernelEx(HostLoop()),
    )
    beta_vec = Float64[Float64(b) for b in betas]
    L = Int(ladders)
    check_tempering_setup(s, moves, beta_vec, L)
    K = length(beta_vec)
    R = L * K
    systems = Vector{typeof(s)}(undef, R)
    copies = Vector{typeof(moves)}(undef, R)
    base_seed = rng_seed(s)
    for l in 1:L, k in 1:K
        c = (l - 1) * K + k
        systems[c] = reseeded_at_beta(s, beta_vec[k], replica_seed(base_seed, c))
        copies[c] = duplicate(moves)
    end
    swap_key = reinterpret(UInt128, replica_seed(base_seed, R + 1)) % UInt64
    direction = zeros(Int, K, L)
    direction[1, :] .= 1
    return TemperingBatch(
        systems, copies, beta_vec, L, swap_key,
        zeros(UInt64, K - 1, L), zeros(Int, K - 1, L), zeros(Int, K - 1, L),
        direction, zeros(Int, L), 0,
    )
end

Base.length(tb::TemperingBatch) = length(tb.systems)
nchains(tb::TemperingBatch) = length(tb.systems)
chain(tb::TemperingBatch, c::Int) = tb.systems[c]

"""
    swap_rates(tb::TemperingBatch) -> Vector{Float64}

Observed swap acceptance rate for each adjacent inverse-temperature pair `(k, k + 1)`,
pooled across all ladders of `tb`. Returns `0.0` for a pair with no swap attempts yet.
"""
function swap_rates(tb::TemperingBatch)
    K = length(tb.betas)
    rates = Vector{Float64}(undef, K - 1)
    for k in 1:(K - 1)
        acc = 0
        att = 0
        for l in 1:(tb.ladders)
            acc += tb.swap_accepted[k, l]
            att += tb.swap_attempts[k, l]
        end
        rates[k] = att > 0 ? acc / att : 0.0
    end
    return rates
end

"""
    round_trips(tb::TemperingBatch) -> Int

Total number of completed round trips (`1 -> K -> 1`) summed across all ladders of `tb`.
"""
function round_trips(tb::TemperingBatch)
    total = 0
    for l in 1:(tb.ladders)
        total += tb.trips[l]
    end
    return total
end

# ---------------------------------------------------------------------------------------------
# Exact canonical log-weight, in-place configuration swap, and cache refresh

function potential_action(::Primitive, s::System, τ::Float64)
    n = nparticles(s)
    vsum = 0.0
    for p in 1:n, j in 1:(s.M)
        vsum += s.pot[j, p]
    end
    return τ * vsum
end

function potential_action(::TakahashiImada, s::System, τ::Float64)
    n = nparticles(s)
    if coupled_forces(s)
        vsum = 0.0
        for p in 1:n, j in 1:(s.M)
            vsum += s.pot[j, p]
        end
        fsum = 0.0
        for j in 1:(s.M)
            fsum += force_sum(s, j)
        end
        return τ * vsum + (τ^3 * s.λ / 12) * fsum
    else
        wsum = 0.0
        for p in 1:n, j in 1:(s.M)
            v = potential_and_gradient!(s.work.gradient, s.potential, view(s.r, :, j, p))
            wsum += v + τ^2 * s.λ / 12 * sum_abs2(s.work.gradient)
        end
        return τ * wsum
    end
end

# Configuration log-weight ln W(X; τ) up to the configuration-independent kinetic
# normalisation (4πλτ)^(-dNM/2), which cancels identically in canonical swaps at fixed N, M.
function config_log_weight(s::System, τ::Float64)
    n = nparticles(s)
    M = s.M
    lw = 0.0
    for p in 1:n, j in 1:M
        p′, j′ = successor(s, p, j)
        lw += torus_log_propagator(view(s.r, :, j, p), view(s.r, :, j′, p′), s.L, s.λ, τ)
    end
    lw -= potential_action(s.action, s, τ)
    if interacting(s.interaction)
        for j in 1:M, p in 1:(n - 1)
            p′, j′ = successor(s, p, j)
            for q in (p + 1):n
                q′, _ = successor(s, q, j)
                u = if is_anisotropic(s.interaction)
                    g = bead_term_at(s.interaction, view(s.r, :, j, p), view(s.r, :, j, q), s.L)
                    g′ = bead_term_at(s.interaction, view(s.r, :, j′, p′), view(s.r, :, j′, q′), s.L)
                    bead_pair_action(s.interaction, g, g′, τ)
                else
                    rr, rr′, dd = link_geometry(
                        s.interaction,
                        view(s.r, :, j, p), view(s.r, :, j′, p′),
                        view(s.r, :, j, q), view(s.r, :, j′, q′),
                        NoShift(), s.L,
                    )
                    pair_action(s.interaction, rr, rr′, dd, τ, s.λ)
                end
                u == -Inf && return -Inf
                lw += u
            end
        end
    end
    return lw
end

function refresh_swapped_caches!(s::System)
    n = nparticles(s)
    M = s.M
    for p in 1:n
        for j in 1:M
            s.pot[j, p] = bead_potential(s, view(s.r, :, j, p), j)
        end
        refresh_bounds!(s, p)
    end
    if pair_cached(s)
        for j in 1:M, p in 1:n
            s.pairs[p, p, j] = 0.0
            for q in (p + 1):n
                u = link_action(s, p, q, j)
                s.pairs[q, p, j] = u
                s.pairs[p, q, j] = u
            end
        end
    end
    invalidate_forces!(s)
    return nothing
end

function swap_configurations!(s1::System, s2::System)
    n = nparticles(s1)
    M = s1.M
    dim = s1.dim
    for p in 1:n, j in 1:M, d in 1:dim
        s1.r[d, j, p], s2.r[d, j, p] = s2.r[d, j, p], s1.r[d, j, p]
    end
    for p in 1:n
        s1.next[p], s2.next[p] = s2.next[p], s1.next[p]
        s1.prev[p], s2.prev[p] = s2.prev[p], s1.prev[p]
    end
    c1, c2 = state_count(s1.state), state_count(s2.state)
    h1, sl1, g1, l1 = state_head(s1.state), state_slice(s1.state), state_gap(s1.state), state_limit(s1.state)
    h2, sl2, g2, l2 = state_head(s2.state), state_slice(s2.state), state_gap(s2.state), state_limit(s2.state)
    set_state_count!(s1.state, c2)
    set_state_worm!(s1.state, h2, sl2, g2, l2)
    set_state_count!(s2.state, c1)
    set_state_worm!(s2.state, h1, sl1, g1, l1)
    refresh_swapped_caches!(s1)
    refresh_swapped_caches!(s2)
    return nothing
end

# Number of active disjoint pairs per ladder in a DEO round of given parity:
# parity == 0 proposes odd pairs k = 1, 3, ...; parity == 1 proposes even pairs k = 2, 4, ...
@inline deo_pair_count(K::Int, parity::Int) = parity == 0 ? (K ÷ 2) : ((K - 1) ÷ 2)

# Canonical parallel-tempering swap between adjacent slots (k, k + 1) in ladder l.
# Acceptance log-ratio:
#   Δ = ln W(X_{k+1}; β_k) + ln W(X_k; β_{k+1}) - ln W(X_k; β_k) - ln W(X_{k+1}; β_{k+1})
# The kinetic prefactors (4πλτ)^(-dNM/2) cancel identically at fixed N and M.
# Disjoint pairs within one DEO parity touch disjoint chains and at most one pair per ladder
# touches k == 1, so round-trip updates require no atomic operations.
function deo_swap_pair!(b::Chains, ts::TemperingState, l::Int, k::Int)
    c1 = (l - 1) * ts.K + k
    c2 = c1 + 1
    s1 = chain(b, c1)
    s2 = chain(b, c2)
    τ1, τ2 = s1.τ, s2.τ
    Δ = config_log_weight(s2, τ1) + config_log_weight(s1, τ2) -
        config_log_weight(s1, τ1) - config_log_weight(s2, τ2)
    stream_id = UInt64((l - 1) * (ts.K - 1) + k)
    rng = PhiloxStream(ts.swap_key, stream_id, view(ts.swap_counters, k, l))
    u = uniform(rng)
    ts.swap_attempts[k, l] += 1
    if Δ >= 0.0 || (Δ > -Inf && log(u) < Δ)
        swap_configurations!(s1, s2)
        ts.swap_accepted[k, l] += 1
        d1 = ts.direction[k, l]
        d2 = ts.direction[k + 1, l]
        ts.direction[k, l] = d2
        ts.direction[k + 1, l] = d1
        if k == 1
            if d2 == -1
                ts.trips[l] += 1
            end
            ts.direction[1, l] = 1
        end
        if k + 1 == ts.K
            if d1 == 1
                ts.direction[ts.K, l] = -1
            end
        end
    end
    return nothing
end

# ---------------------------------------------------------------------------------------------
# Batching, host loop, and public drivers

function tempering_chains(tb::TemperingBatch, observables::Tuple, executor::KernelEx)
    s = first(tb.systems)
    K, L = length(tb.betas), tb.ladders
    R, layout, n = L * K, executor.layout, capacity(s)
    betas_all = Vector{Float64}(undef, R)
    taus_all = Vector{Float64}(undef, R)
    for l in 1:L, k in 1:K
        c = (l - 1) * K + k
        betas_all[c] = tb.betas[k]
        taus_all[c] = tb.betas[k] / s.M
    end
    setup = (; s.dim, s.M, β = betas_all, τ = taus_all, s.L, s.λ, s.potential, s.interaction, s.action, s.ensemble)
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
    b = Chains(
        layout, setup, arrays, work, forces, cells, counters, rand(s.rng, UInt64), executor.shared_choices,
        map(m -> batched(m, layout, R), first(tb.moves)), map(o -> batched(o, layout, R), observables),
    )
    for c in 1:R
        copy_configuration!(chain(b, c), tb.systems[c])
        foreach(copy_move!, chain_moves(b, c), tb.moves[c])
    end
    return b
end

function tempering_state(tb::TemperingBatch)
    return TemperingState(
        length(tb.betas), tb.ladders, tb.swap_key,
        copy(tb.swap_counters), copy(tb.swap_accepted), copy(tb.swap_attempts),
        copy(tb.direction), copy(tb.trips),
    )
end

function sweep_host!(b::Chains, cumulative::Tuple, rem::Int, tune::Bool)
    Threads.@threads for c in 1:nchains(b)
        sweep!(chain(b, c), chain_moves(b, c), cumulative, rem, (), typemax(Int), tune)
    end
    return nothing
end

function observe_host!(b::Chains)
    Threads.@threads for c in 1:nchains(b)
        s = chain(b, c)
        observe_all!(chain_observables(b, c), s, sector(s))
    end
    return nothing
end

function deo_swap_host!(b::Chains, ts::TemperingState, parity::Int, npairs::Int)
    Threads.@threads for idx in 1:(ts.L * npairs)
        l = (idx - 1) ÷ npairs + 1
        p = (idx - 1) % npairs + 1
        k = 2 * p - 1 + parity
        deo_swap_pair!(b, ts, l, k)
    end
    return nothing
end

function tempering_loop!(
        ::KernelEx{HostLoop}, b::Chains, ts::TemperingState, cumulative::Tuple,
        steps::Int, every::Int, swap_every::Int, tune::Bool, observe::Bool, parity::Int,
    )
    done = 0
    next_obs = observe ? every : typemax(Int)
    next_swap = swap_every
    while done < steps
        next_stop = min(steps, min(next_obs, next_swap))
        rem = next_stop - done
        rem > 0 && sweep_host!(b, cumulative, rem, tune)
        done = next_stop
        if observe && done == next_obs
            observe_host!(b)
            next_obs += every
        end
        if done == next_swap
            npairs = deo_pair_count(ts.K, parity)
            npairs > 0 && deo_swap_host!(b, ts, parity, npairs)
            parity = 1 - parity
            next_swap += swap_every
        end
    end
    return parity
end

function run_tempering!(
        tb::TemperingBatch, observables::Tuple, executor::KernelEx,
        steps::Int, every::Int, swap_every::Int, tune::Bool,
    )
    b = to_device(executor, tempering_chains(tb, observables, executor))
    ts = to_device(executor, tempering_state(tb))
    parity = tempering_loop!(executor, b, ts, cumulative_weights(b.moves), steps, every, swap_every, tune, !isempty(observables), tb.parity)
    h = to_host(executor, b)
    ts_host = to_host(executor, ts)
    for c in 1:nchains(tb)
        copy_configuration!(tb.systems[c], chain(h, c))
        foreach(copy_move!, tb.moves[c], chain_moves(h, c))
    end
    copyto!(tb.swap_counters, ts_host.swap_counters)
    copyto!(tb.swap_accepted, ts_host.swap_accepted)
    copyto!(tb.swap_attempts, ts_host.swap_attempts)
    copyto!(tb.direction, ts_host.direction)
    copyto!(tb.trips, ts_host.trips)
    tb.parity = parity
    return h
end

"""
    thermalise!(tb::TemperingBatch; steps, swap_every = 10, executor = KernelEx(HostLoop()))

Thermalise every chain of `tb` for `steps` Monte Carlo moves while tuning move sizes and
performing a deterministic even-odd (DEO) swap round every `swap_every` moves, entirely on
the device of `executor`. Returns `nothing`.
"""
function thermalise!(tb::TemperingBatch; steps::Integer, swap_every::Integer = 10, executor::KernelEx = KernelEx(HostLoop()))
    steps >= 0 || throw(ArgumentError("steps must be non-negative"))
    swap_every >= 1 || throw(ArgumentError("swap_every must be positive"))
    check_thermalise(first(tb.systems), first(tb.moves))
    run_tempering!(tb, (), executor, Int(steps), typemax(Int), Int(swap_every), true)
    return nothing
end

function check_tempering_observables(tb::TemperingBatch, observables_per_temp::AbstractVector)
    K = length(tb.betas)
    length(observables_per_temp) == K ||
        throw(ArgumentError("expected $K observable tuples (one per temperature), got $(length(observables_per_temp))"))
    for k in 1:K
        obs = values(observables_per_temp[k])
        all(is_batchable_observable, obs) ||
            throw(ArgumentError("a tempering batch measures Z-sector observables only"))
        check_measure(tb.systems[k], tb.moves[k], obs)
    end
    return nothing
end

"""
    measure!(tb::TemperingBatch, observables_per_temp;
             steps, every = 10, swap_every = 10, executor = KernelEx(HostLoop()))

Run every chain of `tb` for `steps` Monte Carlo moves with frozen move sizes, sampling
observables every `every` moves and performing a DEO swap round every `swap_every` moves,
entirely on the device of `executor`. `observables_per_temp` is a vector of `K` observable
tuples (or named tuples), one per inverse temperature; at the end of the run, samples from
all `ladders` chains at temperature `k` are pooled into `observables_per_temp[k]`. Returns
`nothing`.
"""
function measure!(
        tb::TemperingBatch, observables_per_temp::AbstractVector{<:Tuple};
        steps::Integer, every::Integer = 10, swap_every::Integer = 10,
        executor::KernelEx = KernelEx(HostLoop()),
    )
    steps >= 0 || throw(ArgumentError("steps must be non-negative"))
    every >= 1 || throw(ArgumentError("every must be positive"))
    swap_every >= 1 || throw(ArgumentError("swap_every must be positive"))
    check_tempering_observables(tb, observables_per_temp)
    h = run_tempering!(tb, first(observables_per_temp), executor, Int(steps), Int(every), Int(swap_every), false)
    K = length(tb.betas)
    for k in 1:K, l in 1:(tb.ladders)
        c = (l - 1) * K + k
        pool!(observables_per_temp[k], chain_observables(h, c))
    end
    return nothing
end

function measure!(
        tb::TemperingBatch, observables_per_temp::AbstractVector{<:NamedTuple};
        steps::Integer, every::Integer = 10, swap_every::Integer = 10,
        executor::KernelEx = KernelEx(HostLoop()),
    )
    steps >= 0 || throw(ArgumentError("steps must be non-negative"))
    every >= 1 || throw(ArgumentError("every must be positive"))
    swap_every >= 1 || throw(ArgumentError("swap_every must be positive"))
    check_tempering_observables(tb, observables_per_temp)
    h = run_tempering!(tb, values(first(observables_per_temp)), executor, Int(steps), Int(every), Int(swap_every), false)
    K = length(tb.betas)
    for k in 1:K, l in 1:(tb.ladders)
        c = (l - 1) * K + k
        pool!(values(observables_per_temp[k]), chain_observables(h, c))
    end
    return nothing
end
