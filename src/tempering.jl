# Non-reversible parallel tempering (Syed et al., J. R. Stat. Soc. B 84, 321 (2022),
# arXiv:1905.02939) with the deterministic even-odd (DEO) swap schedule. It depends on
# replicas.jl and run.jl, and nothing depends on it. Every replica owns its system, moves and
# generator; local exploration runs in parallel through an executor, and swaps run in
# deterministic pair order using the ladder's own generator, so SerialEx and ThreadedEx are
# bit-identical (docs/architecture/decisions/0089-non-reversible-tempering.md).

const WALK_NONE = Int8(0)
const WALK_UP = Int8(1)
const WALK_DOWN = Int8(-1)

# Deterministic 126-bit seed for the swap generator derived from the replica seeds, using the
# same SplitMix64 mixing as `replica_seed` so it never coincides with any system's stream.
function tempering_seed(systems::AbstractVector{<:System})
    h = UInt64(0x243f6a8885a308d3)
    for s in systems
        bits = reinterpret(UInt128, rng_seed(s))
        lo = UInt64(bits & typemax(UInt64))
        hi = UInt64(bits >> 64)
        h = splitmix64(h ⊻ splitmix64(splitmix64(lo) ⊻ hi))
    end
    a = splitmix64(h)
    b = splitmix64(a)
    return Int128((UInt128(1) << 126) | (UInt128(a >> 2) << 64) | UInt128(b))
end

# Deterministic 126-bit seed for one DEO pair `(pair_idx, pair_idx + 1)` on swap round
# `round`, derived from the ladder's base seed so paired MPI ranks decide identically without
# a central coordinator.
function pair_swap_seed(base_seed::Int128, round::Int, pair_idx::Int)
    bits = reinterpret(UInt128, base_seed)
    lo = UInt64(bits & typemax(UInt64))
    hi = UInt64(bits >> 64)
    h = splitmix64(splitmix64(splitmix64(lo) ⊻ hi) ⊻ UInt64(round))
    h = splitmix64(h ⊻ UInt64(pair_idx))
    a = splitmix64(h)
    b = splitmix64(a)
    return Int128((UInt128(1) << 126) | (UInt128(a >> 2) << 64) | UInt128(b))
end

has_worm(::Tuple{}) = false
has_worm(::Tuple{OpenClose, Vararg}) = true
has_worm(moves::Tuple) = has_worm(Base.tail(moves))

ensemble_μ(::Canonical) = 0.0
ensemble_μ(e::GrandCanonical) = chemical_potential(e)

present_links(s::System) = nparticles(s) * s.M - worm_gap(s)

same_potential(s_a::System, s_b::System) =
    s_a.τ == s_b.τ && s_a.potential == s_b.potential && s_a.action == s_b.action &&
    interaction_self_energy(s_a.interaction) == interaction_self_energy(s_b.interaction)
same_interaction(s_a::System, s_b::System) = s_a.τ == s_b.τ && s_a.interaction == s_b.interaction
same_hamiltonian(s_a::System, s_b::System) = same_potential(s_a, s_b) && same_interaction(s_a, s_b)

# ---------------------------------------------------------------------------------------------
# Exact action evaluation for cross-replica swaps (docs/derivations.md §21).

function kinetic_log_weight(s_cfg::System, τ::Float64)
    total = 0.0
    n = nparticles(s_cfg)
    for p in 1:n, j in 1:s_cfg.M
        link_present(s_cfg, p, j) || continue
        p′, j′ = successor(s_cfg, p, j)
        total += torus_log_propagator(
            view(s_cfg.r, :, j, p), view(s_cfg.r, :, j′, p′), s_cfg.L, s_cfg.λ, τ,
        )
    end
    return total
end

function cached_potential_sum(s::System)
    total = 0.0
    n = nparticles(s)
    @inbounds for p in 1:n, j in 1:s.M # bounds: n <= capacity(s), pot is M × capacity(s)
        bead_present(s, p, j) || continue
        total += s.pot[j, p]
    end
    return total
end

function cross_potential_sum(s_eval::System, s_cfg::System)
    total = 0.0
    n = nparticles(s_cfg)
    for p in 1:n, j in 1:s_cfg.M
        bead_present(s_cfg, p, j) || continue
        total += bead_potential(s_eval, view(s_cfg.r, :, j, p), j)
    end
    return total
end

function cached_pair_action_sum(s::System)
    pair_cached(s) || return cross_pair_action_sum(s, s)
    total = 0.0
    n = nparticles(s)
    @inbounds for j in 1:s.M, p in 1:(n - 1), q in (p + 1):n # bounds: pairs is capacity × capacity × M
        total += s.pairs[q, p, j]
    end
    return total
end

function cross_pair_action_sum(s_eval::System, s_cfg::System)
    total = 0.0
    n = nparticles(s_cfg)
    for j in 1:s_cfg.M, p in 1:(n - 1)
        link_present(s_cfg, p, j) || continue
        p′, j′ = successor(s_cfg, p, j)
        for q in (p + 1):n
            link_present(s_cfg, q, j) || continue
            q′, _ = successor(s_cfg, q, j)
            u = if is_anisotropic(s_eval.interaction)
                g = bead_term_at(s_eval.interaction, view(s_cfg.r, :, j, p), view(s_cfg.r, :, j, q), s_eval.L)
                g′ = bead_term_at(s_eval.interaction, view(s_cfg.r, :, j′, p′), view(s_cfg.r, :, j′, q′), s_eval.L)
                slice_bead_pair_action(s_eval, g, g′, j)
            else
                rr, rr′, dd = link_geometry(
                    s_eval.interaction,
                    view(s_cfg.r, :, j, p), view(s_cfg.r, :, j′, p′),
                    view(s_cfg.r, :, j, q), view(s_cfg.r, :, j′, q′),
                    NoShift(), s_eval.L,
                )
                slice_pair_action(s_eval, rr, rr′, dd, j)
            end
            u == -Inf && return -Inf
            total += u
        end
    end
    return total
end

function cached_weighted_force_sum(s::System)
    total = 0.0
    for j in 1:s.M
        w = force_weight(s, j)
        w == 0.0 && continue
        total += w * force_sum(s, j)
    end
    return total
end

# Σ_p |F_p|² on slice `j` of `s_cfg` evaluated under the Hamiltonian of `s_eval`, using
# `s_eval.work` as scratch space. Handles any particle count n <= capacity(s_eval).
function cross_slice_force_sum(s_eval::System, s_cfg::System, j::Int)
    x, present, F, g = s_eval.work.trial, s_eval.work.present, s_eval.work.forces, s_eval.work.gradient
    n = nparticles(s_cfg)
    dim = s_eval.dim
    L = s_eval.L
    @inbounds for p in 1:n # bounds: n <= capacity(s_cfg) == capacity(s_eval), j in 1:M, d in 1:dim
        present[p] = bead_present(s_cfg, p, j)
        for d in 1:dim
            x[d, p] = s_cfg.r[d, j, p]
        end
    end
    @inbounds for p in 1:n # bounds: n <= capacity(s_eval), g has length dim, F is dim × capacity(s_eval)
        present[p] || continue
        potential_and_gradient!(g, s_eval.potential, view(x, :, p))
        for d in 1:dim
            F[d, p] = g[d]
        end
    end
    @inbounds for p in 1:(n - 1) # bounds: p < q <= n <= capacity(s_eval), x and F are dim × capacity(s_eval)
        present[p] || continue
        for q in (p + 1):n
            present[q] || continue
            rr = 0.0
            for d in 1:dim
                Δ = min_image(x[d, p] - x[d, q], L)
                g[d] = Δ
                rr += Δ^2
            end
            u = pair_gradient(s_eval.interaction, rr)
            for d in 1:dim
                F[d, p] += u * g[d]
                F[d, q] -= u * g[d]
            end
        end
    end
    total = 0.0
    @inbounds for p in 1:n # bounds: n <= capacity(s_eval), F is dim × capacity(s_eval)
        present[p] || continue
        for d in 1:dim
            total += F[d, p]^2
        end
    end
    return total
end

function cross_weighted_force_sum(s_eval::System, s_cfg::System)
    total = 0.0
    for j in 1:s_cfg.M
        w = force_weight(s_eval, j)
        w == 0.0 && continue
        total += w * cross_slice_force_sum(s_eval, s_cfg, j)
    end
    return total
end

# Pair-action contribution u_a(X_b) + u_b(X_a) - u_a(X_a) - u_b(X_b) to the swap log ratio.
# When both replicas wrap the same base interaction in `ScaledInteraction` at the same τ,
# positive scales read the ratio directly from the cached pair sums without re-evaluating
# `pair_action`, while a zero-scale ideal-gas rung skips its own zero cross sum and still
# checks the interacting rung for hard-core overlaps.
function pair_action_swap_delta(s_a::System, s_b::System)
    u_a, u_b = s_a.interaction, s_b.interaction
    if u_a isa ScaledInteraction && u_b isa ScaledInteraction &&
            s_a.τ == s_b.τ && u_a.interaction == u_b.interaction
        α_a, α_b = u_a.scale, u_b.scale
        if α_a == 0.0 && α_b == 0.0
            return 0.0
        elseif α_a > 0.0 && α_b > 0.0
            return (α_a / α_b - 1.0) * cached_pair_action_sum(s_b) +
                (α_b / α_a - 1.0) * cached_pair_action_sum(s_a)
        elseif α_a == 0.0
            u_b_on_a = cross_pair_action_sum(s_b, s_a)
            u_b_on_a == -Inf && return -Inf
            return u_b_on_a - cached_pair_action_sum(s_b)
        else
            u_ab = cross_pair_action_sum(s_a, s_b)
            u_ab == -Inf && return -Inf
            return u_ab - cached_pair_action_sum(s_a)
        end
    end
    u_ab = cross_pair_action_sum(s_a, s_b)
    u_ab == -Inf && return -Inf
    u_b_on_a = cross_pair_action_sum(s_b, s_a)
    u_b_on_a == -Inf && return -Inf
    return u_ab + u_b_on_a - cached_pair_action_sum(s_a) - cached_pair_action_sum(s_b)
end

# Exact log acceptance ratio ln[π_a(X_b) π_b(X_a) / (π_a(X_a) π_b(X_b))] for swapping
# configurations between replicas `a` and `b` (docs/derivations.md §21).
# At fixed β and M (same τ, so the free-particle kinetic action K and propagator
# normalisation cancel identically), this reduces to
#     ln A = -[(U_a(X_b) + U_b(X_a)) - (U_a(X_a) + U_b(X_b))],
# where U_k is the full external-potential, pair-action and (for coupled TakahashiImada)
# total-force action of replica k (Zhao & Todo, Phys. Rev. E 113, 065304 (2026)).
function log_weight_difference(s_a::System, m_a::Tuple, s_b::System, m_b::Tuple)
    Δ = (s_a.β * ensemble_μ(s_a.ensemble) - s_b.β * ensemble_μ(s_b.ensemble)) *
        (nparticles(s_b) - nparticles(s_a))

    if has_worm(m_a)
        oc_a, oc_b = worm_move(m_a), worm_move(m_b)
        mbar_a, mbar_b = largest_gap(oc_a, s_a), largest_gap(oc_b, s_b)
        if worm_open(s_b)
            worm_gap(s_b) <= mbar_a || return -Inf
            Δ += log_sector_constant(oc_a, s_a, mbar_a, nparticles(s_b)) -
                log_sector_constant(oc_b, s_b, mbar_b, nparticles(s_b))
        end
        if worm_open(s_a)
            worm_gap(s_a) <= mbar_b || return -Inf
            Δ += log_sector_constant(oc_b, s_b, mbar_b, nparticles(s_a)) -
                log_sector_constant(oc_a, s_a, mbar_a, nparticles(s_a))
        end
    elseif worm_open(s_a) || worm_open(s_b)
        return -Inf
    end

    # Fast path when both replicas share β, V, U and action (e.g. a μ-only ladder).
    same_hamiltonian(s_a, s_b) && return Δ

    if s_a.τ != s_b.τ
        Δ -= 0.5 * s_a.dim * (present_links(s_b) - present_links(s_a)) * log(s_a.τ / s_b.τ)
        Δ += kinetic_log_weight(s_b, s_a.τ) + kinetic_log_weight(s_a, s_b.τ) -
            kinetic_log_weight(s_a, s_a.τ) - kinetic_log_weight(s_b, s_b.τ)
    end

    if !same_potential(s_a, s_b)
        Δ += -s_a.τ * cross_potential_sum(s_a, s_b) - s_b.τ * cross_potential_sum(s_b, s_a) +
            s_a.τ * cached_potential_sum(s_a) + s_b.τ * cached_potential_sum(s_b)
    end

    if interacting(s_a.interaction) && !same_interaction(s_a, s_b)
        Δ_pair = pair_action_swap_delta(s_a, s_b)
        Δ_pair == -Inf && return -Inf
        Δ += Δ_pair
    end

    if coupled_forces(s_a)
        Δ += -cross_weighted_force_sum(s_a, s_b) -
            cross_weighted_force_sum(s_b, s_a) +
            cached_weighted_force_sum(s_a) +
            cached_weighted_force_sum(s_b)
    end

    return Δ
end

# Single-replica contribution ln[π_eval(X_cfg) / π_eval(X_eval)] to the swap log acceptance
# ratio. Uses only the caches of `s_eval` and the raw configuration `(r, next, count, worm)` of
# `s_cfg`, so two paired MPI ranks each compute their own half and sum `half_a + half_b`.
function half_log_weight_difference(s_eval::System, m_eval::Tuple, s_cfg::System, m_cfg::Tuple)
    Δ = s_eval.β * ensemble_μ(s_eval.ensemble) * (nparticles(s_cfg) - nparticles(s_eval))

    if has_worm(m_eval)
        oc_eval = worm_move(m_eval)
        mbar_eval = largest_gap(oc_eval, s_eval)
        if worm_open(s_cfg)
            worm_gap(s_cfg) <= mbar_eval || return -Inf
            Δ += log_sector_constant(oc_eval, s_eval, mbar_eval, nparticles(s_cfg))
        end
        if worm_open(s_eval)
            Δ -= log_sector_constant(oc_eval, s_eval, mbar_eval, nparticles(s_eval))
        end
    elseif worm_open(s_eval) || worm_open(s_cfg)
        return -Inf
    end

    same_hamiltonian(s_eval, s_cfg) && return Δ

    if s_eval.τ != s_cfg.τ
        Δ -= 0.5 * s_eval.dim * (present_links(s_cfg) - present_links(s_eval)) * log(s_eval.τ)
        Δ += kinetic_log_weight(s_cfg, s_eval.τ) - kinetic_log_weight(s_eval, s_eval.τ)
    end

    if !same_potential(s_eval, s_cfg)
        Δ += -s_eval.τ * cross_potential_sum(s_eval, s_cfg) + s_eval.τ * cached_potential_sum(s_eval)
    end

    if interacting(s_eval.interaction) && !same_interaction(s_eval, s_cfg)
        u = cross_pair_action_sum(s_eval, s_cfg)
        u == -Inf && return -Inf
        Δ += u - cached_pair_action_sum(s_eval)
    end

    if coupled_forces(s_eval)
        Δ += -cross_weighted_force_sum(s_eval, s_cfg) +
            cached_weighted_force_sum(s_eval)
    end

    return Δ
end

# ---------------------------------------------------------------------------------------------
# Configuration exchange and cache refresh.

function swap_arrays!(a::AbstractArray{T}, b::AbstractArray{T}) where {T}
    @inbounds for i in eachindex(a, b) # bounds: eachindex checks matching axes
        a[i], b[i] = b[i], a[i]
    end
    return nothing
end

function refresh_potential!(s::System)
    n = nparticles(s)
    @inbounds for p in 1:n, j in 1:s.M # bounds: n <= capacity(s), pot is M × capacity(s)
        s.pot[j, p] = bead_potential(s, view(s.r, :, j, p), j)
    end
    return nothing
end

function refresh_bounds_and_cells!(s::System)
    pruned(s) || return nothing
    if cells_active(s)
        fill!(s.cells.head, 0)
        fill!(s.cells.next, 0)
        fill!(s.cells.prev, 0)
        fill!(s.cells.cell, 0)
        s.cells.max_radius[] = 0.0
    end
    for p in 1:nparticles(s)
        refresh_bounds!(s, p)
    end
    return nothing
end

function refresh_pairs!(s::System)
    pair_cached(s) || return nothing
    if s.interaction isa ScaledInteraction && s.interaction.scale == 0.0
        fill!(s.pairs, 0.0)
        return nothing
    end
    n = nparticles(s)
    @inbounds for j in 1:s.M, p in 1:n # bounds: n <= capacity(s), pairs is capacity × capacity × M
        s.pairs[p, p, j] = 0.0
        lp = link_present(s, p, j)
        for q in (p + 1):n
            u = lp && link_present(s, q, j) ? link_action(s, p, q, j) : 0.0
            s.pairs[q, p, j] = u
            s.pairs[p, q, j] = u
        end
    end
    return nothing
end

function refresh_all_caches!(s::System)
    refresh_potential!(s)
    refresh_bounds_and_cells!(s)
    refresh_pairs!(s)
    invalidate_forces!(s)
    return nothing
end

function swap_configurations!(s_a::System, m_a::Tuple, s_b::System, m_b::Tuple)
    swap_arrays!(s_a.r, s_b.r)
    swap_arrays!(s_a.next, s_b.next)
    swap_arrays!(s_a.prev, s_b.prev)
    na, nb = nparticles(s_a), nparticles(s_b)
    set_state_count!(s_a.state, nb)
    set_state_count!(s_b.state, na)

    ha, sa, ga = worm_state(s_a)
    hb, sb, gb = worm_state(s_b)
    if has_worm(m_a)
        mbar_a = largest_gap(worm_move(m_a), s_a)
        mbar_b = largest_gap(worm_move(m_b), s_b)
        if gb == 0
            set_worm!(s_a, 0, 0, 0, 0)
        else
            set_worm!(s_a, hb, sb, gb, mbar_a)
        end
        if ga == 0
            set_worm!(s_b, 0, 0, 0, 0)
        else
            set_worm!(s_b, ha, sa, ga, mbar_b)
        end
    end

    same_pot = same_potential(s_a, s_b)
    same_int = same_interaction(s_a, s_b)

    if same_pot
        swap_arrays!(s_a.pot, s_b.pot)
    else
        refresh_potential!(s_a)
        refresh_potential!(s_b)
    end

    if pruned(s_a) && pruned(s_b)
        swap_arrays!(s_a.radius, s_b.radius)
        if cells_active(s_a) && cells_active(s_b) && s_a.cells.ncells == s_b.cells.ncells
            swap_arrays!(s_a.cells.head, s_b.cells.head)
            swap_arrays!(s_a.cells.next, s_b.cells.next)
            swap_arrays!(s_a.cells.prev, s_b.cells.prev)
            swap_arrays!(s_a.cells.cell, s_b.cells.cell)
            s_a.cells.max_radius[], s_b.cells.max_radius[] = s_b.cells.max_radius[], s_a.cells.max_radius[]
        else
            cells_active(s_a) && refresh_bounds_and_cells!(s_a)
            cells_active(s_b) && refresh_bounds_and_cells!(s_b)
        end
    else
        refresh_bounds_and_cells!(s_a)
        refresh_bounds_and_cells!(s_b)
    end

    if pair_cached(s_a) && pair_cached(s_b)
        if same_int
            swap_arrays!(s_a.pairs, s_b.pairs)
        else
            refresh_pairs!(s_a)
            refresh_pairs!(s_b)
        end
    else
        refresh_pairs!(s_a)
        refresh_pairs!(s_b)
    end

    if coupled_forces(s_a)
        if same_pot && same_int
            swap_arrays!(s_a.force_cache.forces, s_b.force_cache.forces)
            swap_arrays!(s_a.force_cache.sums, s_b.force_cache.sums)
            swap_arrays!(s_a.force_cache.stale, s_b.force_cache.stale)
        else
            invalidate_forces!(s_a)
            fill!(s_a.force_cache.forces, 0.0)
            invalidate_forces!(s_b)
            fill!(s_b.force_cache.forces, 0.0)
        end
    end
    return nothing
end

# ---------------------------------------------------------------------------------------------
# Tempering

"""
    Tempering(systems, moves; seed)

Non-reversible parallel tempering (Syed et al., J. R. Stat. Soc. B 84, 321 (2022)) across a
ladder of `K >= 2` replicas with the deterministic even-odd (DEO) swap schedule. Every
replica in `systems` must share the spatial dimension, bead count `M`, box side `L`, kinetic
scale `λ`, and stored particle capacity (fixed `N` in [`Canonical`](@ref), `capacity` in
[`GrandCanonical`](@ref)), and no two entries may alias the same [`System`](@ref).

`moves` is either a vector of `K` move tuples (one per replica) or a single move tuple,
which is duplicated once per replica so that replicas share no mutable state. Swaps are drawn
from a dedicated `Xoshiro` generator seeded by `seed` (by default derived deterministically
from the seeds of `systems`), so [`SerialEx`](@ref) and [`ThreadedEx`](@ref) give
bit-identical results.

Index `t[i]` reads the `i`-th replica system, `length(t)` is `K`, [`swap_rates`](@ref)
returns the `K - 1` adjacent swap acceptance rates, and [`round_trips`](@ref) counts
completed `1 -> K -> 1` traversals across the ladder.
"""
mutable struct Tempering{S <: System, M <: Tuple}
    const systems::Vector{S}
    const moves::Vector{M}
    const swap_attempts::Vector{Int}
    const swap_accepts::Vector{Int}
    const direction::Vector{Int8}
    trips::Int
    even::Bool
    rounds::Int
    const seed::Int128
    const rng::Xoshiro
end

function Tempering(
        systems::AbstractVector{S}, moves::AbstractVector{M};
        seed::Integer = tempering_seed(systems),
    ) where {S <: System, M <: Tuple}
    K = length(systems)
    K >= 2 || throw(ArgumentError("tempering needs at least 2 replicas, got $K"))
    length(moves) == K || throw(ArgumentError("need one move tuple per replica: got $(length(moves)) for $K replicas"))
    allunique(objectid, systems) || throw(ArgumentError("replicas must be distinct System instances"))
    typemin(Int128) <= seed <= typemax(Int128) || throw(ArgumentError("seed must fit in an Int128"))

    s1 = first(systems)
    for i in 2:K
        si = systems[i]
        si.dim == s1.dim || throw(ArgumentError("replica $i has dim = $(si.dim), expected $(s1.dim)"))
        si.M == s1.M || throw(ArgumentError("replica $i has M = $(si.M), expected $(s1.M)"))
        si.L == s1.L || throw(ArgumentError("replica $i has L = $(si.L), expected $(s1.L)"))
        si.λ == s1.λ || throw(ArgumentError("replica $i has λ = $(si.λ), expected $(s1.λ)"))
        capacity(si) == capacity(s1) ||
            throw(ArgumentError("replica $i has capacity $(capacity(si)), expected $(capacity(s1))"))
    end
    for m in moves
        cumulative_weights(m)
    end

    dir = fill(WALK_NONE, K)
    dir[1] = WALK_UP
    base_seed = Int128(seed)
    return Tempering{S, M}(
        Vector{S}(systems), Vector{M}(moves),
        zeros(Int, K - 1), zeros(Int, K - 1),
        dir, 0, true, 0, base_seed, Xoshiro(base_seed),
    )
end

function Tempering(
        systems::AbstractVector{S}, moves::M;
        seed::Integer = tempering_seed(systems),
    ) where {S <: System, M <: Tuple}
    return Tempering(systems, [duplicate(moves) for _ in eachindex(systems)]; seed)
end

Base.length(t::Tempering) = length(t.systems)
Base.eachindex(t::Tempering) = eachindex(t.systems)
Base.getindex(t::Tempering, i::Int) = t.systems[i]

"""
    swap_rates(t::Tempering) -> Vector{Float64}

Acceptance rate of adjacent swap attempts for each of the `K - 1` pairs `(i, i + 1)` since
construction, or `0.0` for a pair with no attempts yet.
"""
function swap_rates(t::Tempering)
    rates = Vector{Float64}(undef, length(t.swap_attempts))
    for i in eachindex(rates)
        n = t.swap_attempts[i]
        rates[i] = n == 0 ? 0.0 : t.swap_accepts[i] / n
    end
    return rates
end

"""
    round_trips(t::Tempering) -> Int

Number of completed `1 -> K -> 1` round trips of configurations across the tempering ladder
since construction.
"""
round_trips(t::Tempering) = t.trips

# One DEO communication round: attempt swaps on all disjoint even or odd adjacent pairs, then
# update round-trip labels and flip the parity.
function swap_round!(t::Tempering)
    K = length(t)
    start = t.even ? 1 : 2
    for i in start:2:(K - 1)
        t.swap_attempts[i] += 1
        s_a, m_a = t.systems[i], t.moves[i]
        s_b, m_b = t.systems[i + 1], t.moves[i + 1]
        Δ = log_weight_difference(s_a, m_a, s_b, m_b)
        if metropolis(t.rng, Δ)
            swap_configurations!(s_a, m_a, s_b, m_b)
            t.swap_accepts[i] += 1
            t.direction[i], t.direction[i + 1] = t.direction[i + 1], t.direction[i]
        end
    end
    if t.direction[K] == WALK_UP
        t.direction[K] = WALK_DOWN
    end
    if t.direction[1] == WALK_DOWN
        t.trips += 1
        t.direction[1] = WALK_UP
    elseif t.direction[1] == WALK_NONE
        t.direction[1] = WALK_UP
    end
    t.even = !t.even
    t.rounds += 1
    return nothing
end

function sweep_from!(
        s::System, moves::Tuple, cumulative::Tuple, offset::Int, chunk::Int,
        observables::Tuple, every::Int, tune::Bool,
    )
    for step in (offset + 1):(offset + chunk)
        select_and_step!(moves, cumulative, rand(s.rng), s, tune)
        step % every == 0 && observe_all!(observables, s, sector(s))
    end
    return nothing
end

function run_tempering_thermalise_local!(t::Tempering, steps::Int, swap_every::Int, executor::AbstractExecutor)
    K = length(t)
    cumulatives = [check_thermalise(t.systems[i], t.moves[i]) for i in 1:K]
    for i in 1:K
        resume_all!(t.moves[i])
    end
    done = 0
    while done < steps
        chunk = min(swap_every, steps - done)
        foreach_replica(
            i -> sweep!(t.systems[i], t.moves[i], cumulatives[i], chunk, (), typemax(Int), true),
            executor, K,
        )
        done += chunk
        chunk == swap_every && swap_round!(t)
    end
    for i in 1:K
        settle_all!(t.moves[i])
    end
    return nothing
end

run_tempering_thermalise!(t::Tempering, steps::Int, swap_every::Int, executor::SerialEx) =
    run_tempering_thermalise_local!(t, steps, swap_every, executor)
run_tempering_thermalise!(t::Tempering, steps::Int, swap_every::Int, executor::ThreadedEx) =
    run_tempering_thermalise_local!(t, steps, swap_every, executor)
run_tempering_thermalise!(t::Tempering, steps::Int, swap_every::Int, executor::AbstractExecutor) =
    throw(missing_extension(executor))

"""
    thermalise!(t::Tempering; steps, swap_every = 100, executor = ThreadedEx())

Apply `steps` local Monte Carlo moves per replica with move-size tuning, performing one
deterministic even-odd swap round after every `swap_every` moves, and settle all move sizes
at the end. Local exploration runs through `executor` ([`SerialEx`](@ref),
[`ThreadedEx`](@ref), or [`MPIEx`](@ref)); `SerialEx` and `ThreadedEx` give bit-identical
results. Returns `nothing`.
"""
function thermalise!(
        t::Tempering; steps::Integer, swap_every::Integer = 100,
        executor::AbstractExecutor = ThreadedEx(),
    )
    steps >= 0 || throw(ArgumentError("steps must be non-negative"))
    swap_every >= 1 || throw(ArgumentError("swap_every must be positive"))
    return run_tempering_thermalise!(t, Int(steps), Int(swap_every), executor)
end

function run_tempering_measure_local!(
        t::Tempering, obs::Vector{O}, steps::Int, swap_every::Int, every::Int,
        executor::AbstractExecutor,
    ) where {O <: Tuple}
    K = length(t)
    cumulatives = [check_measure(t.systems[i], t.moves[i], obs[i]) for i in 1:K]
    done = 0
    while done < steps
        chunk = min(swap_every, steps - done)
        offset = done
        foreach_replica(
            i -> sweep_from!(t.systems[i], t.moves[i], cumulatives[i], offset, chunk, obs[i], every, false),
            executor, K,
        )
        done += chunk
        chunk == swap_every && swap_round!(t)
    end
    return nothing
end

run_tempering_measure!(t::Tempering, obs::Vector{O}, steps::Int, swap_every::Int, every::Int, executor::SerialEx) where {O <: Tuple} =
    run_tempering_measure_local!(t, obs, steps, swap_every, every, executor)
run_tempering_measure!(t::Tempering, obs::Vector{O}, steps::Int, swap_every::Int, every::Int, executor::ThreadedEx) where {O <: Tuple} =
    run_tempering_measure_local!(t, obs, steps, swap_every, every, executor)
run_tempering_measure!(t::Tempering, obs::Vector{O}, steps::Int, swap_every::Int, every::Int, executor::AbstractExecutor) where {O <: Tuple} =
    throw(missing_extension(executor))

function tempering_measure!(
        t::Tempering, obs::Vector{O}; steps::Integer, swap_every::Integer,
        every::Integer, executor::AbstractExecutor,
    ) where {O <: Tuple}
    steps >= 0 || throw(ArgumentError("steps must be non-negative"))
    every >= 1 || throw(ArgumentError("every must be positive"))
    swap_every >= 1 || throw(ArgumentError("swap_every must be positive"))
    K = length(t)
    length(obs) == K || throw(ArgumentError("need one observable tuple per replica: got $(length(obs)) for $K replicas"))
    return run_tempering_measure!(t, obs, Int(steps), Int(swap_every), Int(every), executor)
end

"""
    measure!(t::Tempering, observables; steps, swap_every = 100, every = 10, executor = ThreadedEx())

Apply `steps` local Monte Carlo moves per replica with frozen move sizes, sampling
`observables[i]` on replica `i` every `every` moves and performing one deterministic
even-odd swap round after every `swap_every` moves. `observables` is a vector of `length(t)`
tuples or named tuples, one per replica. Local exploration runs through `executor`
([`SerialEx`](@ref), [`ThreadedEx`](@ref), or [`MPIEx`](@ref)); `SerialEx` and
`ThreadedEx` give bit-identical results. Returns `nothing`.
"""
function measure!(
        t::Tempering, observables::AbstractVector{O}; steps::Integer, swap_every::Integer = 100,
        every::Integer = 10, executor::AbstractExecutor = ThreadedEx(),
    ) where {O <: Tuple}
    return tempering_measure!(t, Vector{O}(observables); steps, swap_every, every, executor)
end

function measure!(
        t::Tempering, observables::AbstractVector{O}; steps::Integer, swap_every::Integer = 100,
        every::Integer = 10, executor::AbstractExecutor = ThreadedEx(),
    ) where {O <: NamedTuple}
    return tempering_measure!(t, [values(o) for o in observables]; steps, swap_every, every, executor)
end
