"""
    MonteCarloMove

A Metropolis–Hastings update of a [`System`](@ref). Moves are passed to [`thermalise!`](@ref)
and [`run!`](@ref) as a tuple, so selection is statically dispatched. Each move counts its
attempts and acceptances in a `stats` field; during thermalisation it tunes its size towards
a target acceptance window, and during measurement its size is frozen.
"""
abstract type MonteCarloMove end

const TUNE_EVERY = 100

"""Attempt and acceptance counts of one move: in total, and in the current tuning window."""
mutable struct MoveStats
    attempted::Int
    accepted::Int
    window_attempted::Int
    window_accepted::Int
end

MoveStats() = MoveStats(0, 0, 0, 0)

"""Fraction of accepted attempts since construction."""
function acceptance_ratio(m::MonteCarloMove)
    c = m.stats
    return c.attempted == 0 ? 0.0 : c.accepted / c.attempted
end

"""Number of attempts since construction."""
attempts(m::MonteCarloMove) = m.stats.attempted

function record!(c::MoveStats, accepted::Bool)
    c.attempted += 1
    c.window_attempted += 1
    if accepted
        c.accepted += 1
        c.window_accepted += 1
    end
    return nothing
end

"""Acceptance rate over the current tuning window; starts the next window."""
function window_rate!(c::MoveStats)
    rate = c.window_accepted / c.window_attempted
    c.window_attempted = 0
    c.window_accepted = 0
    return rate
end

window_full(c::MoveStats) = c.window_attempted >= TUNE_EVERY

@inline metropolis(rng::AbstractRNG, logratio::Float64) = logratio >= 0 || rand(rng) < exp(logratio)

# ---------------------------------------------------------------------------------------------
# Action pieces. All take bead positions as vectors and the system for L, τ, λ.

"""ln of the free propagator ρ₀(x, y; t) up to normalisation: -|x - y|²/4λt (minimum image)."""
@inline free_log_propagator(s::System, x::AbstractVector{Float64}, y::AbstractVector{Float64}, t::Float64) =
    -squared_distance(x, y, s.L) / (4 * s.λ * t)

"""Pair action of the link (a → a′) against (b → b′), with a and a′ displaced by `δ`."""
@inline function pair_link(
        s::System, a::AbstractVector{Float64}, a′::AbstractVector{Float64},
        b::AbstractVector{Float64}, b′::AbstractVector{Float64}, δ = NoShift(),
    )
    rr, rr′, dd = link_geometry(a, a′, b, b′, δ, s.L)
    return pair_action(s.interaction, rr, rr′, dd, s.τ, s.λ)
end

"""
Pair action of the moving link (a on slice j → a′ on slice j+1) against every particle
except `skip1` and `skip2`, whose own links on slice j are left out, and except particles
that `mark_near!` has found out of range of the moved window.
"""
function pair_sum(s::System, a::AbstractVector{Float64}, a′::AbstractVector{Float64}, j::Int, skip1::Int, skip2::Int)
    total = 0.0
    @inbounds for q in 1:s.N
        (q == skip1 || q == skip2 || !s.work.near[q]) && continue
        q′, j′ = successor(s, q, j)
        total += pair_link(s, a, a′, view(s.r, :, j, q), view(s.r, :, j′, q′))
    end
    return total
end

function gather_chain!(buffer::Matrix{Float64}, s::System, p0::Int, j0::Int, m::Int)
    @inbounds for i in 0:m
        p, j = chain_bead(s, p0, j0 + i)
        for d in 1:s.dim
            buffer[d, i + 1] = s.r[d, j, p]
        end
    end
    return buffer
end

"""
Propose a window of m links: columns 1..m+1 of `bridge` become a free-particle bridge from
`start` to `finish` with interior beads sampled by [`levy_bridge!`](@ref).
"""
function propose_bridge!(
        s::System, bridge::Matrix{Float64}, start::AbstractVector{Float64}, finish::AbstractVector{Float64}, m::Int,
    )
    @inbounds for d in 1:s.dim
        bridge[d, 1] = start[d]
        bridge[d, m + 1] = finish[d]
    end
    levy_bridge!(s.rng, view(bridge, :, 1:(m + 1)), s.L, s.λ, s.τ)
    @inbounds for d in 1:s.dim      # keep the fixed end bit-identical to the stored bead
        bridge[d, m + 1] = finish[d]
    end
    return bridge
end

"""
Stable normalisation of log weights: returns (max, Σₖ exp(lw[k] - max)), so that
ln Σₖ exp(lw[k]) = max + ln(total).
"""
function shifted_total(lw::Vector{Float64})
    maxw = -Inf
    for x in lw
        maxw = max(maxw, x)
    end
    total = 0.0
    for x in lw
        total += exp(x - maxw)
    end
    return maxw, total
end

"""
Change of the potential action -τ Σ V over the interior beads 2..m of the chain starting at
particle `p0`, slice `j0`, when they move to the columns of `new`. The new values are stored
in `pot` for `write_chain!`; the old ones come from the system's cache.
"""
function interior_potential_change!(pot::Vector{Float64}, s::System, new::Matrix{Float64}, p0::Int, j0::Int, m::Int)
    ΔV = 0.0
    @inbounds for i in 2:m
        p, j = chain_bead(s, p0, j0 + i - 1)
        v = potential(s.potential, view(new, :, i))
        pot[i] = v
        ΔV += v - s.pot[j, p]
    end
    return -s.τ * ΔV
end

# ---------------------------------------------------------------------------------------------

"""
    CenterOfMass(step)

Rigid displacement of one permutation cycle by δ uniform in [-step, step]^dim. A particle is
chosen uniformly and its whole cycle moves, so the proposal is symmetric. The kinetic action
and the pair action within the cycle are unchanged; the acceptance is
exp(-τ ΔΣV + ΔΣ ln ρ_pair) over the cycle's beads and its links to other particles.
Tuned towards 40–60 % acceptance, with step ≤ L.
"""
mutable struct CenterOfMass <: MonteCarloMove
    step::Float64
    const stats::MoveStats
end

CenterOfMass(step::Real) = CenterOfMass(Float64(step), MoveStats())

function attempt!(move::CenterOfMass, s::System)
    rng, w = s.rng, s.work
    ncycle = 0
    p = rand(rng, 1:s.N)
    while true
        ncycle += 1
        w.cycle[ncycle] = p
        w.incycle[p] = true
        p = s.next[p]
        p == w.cycle[1] && break
    end
    for d in 1:s.dim
        w.shift[d] = move.step * (2 * rand(rng) - 1)
    end

    logratio = 0.0
    @inbounds for c in 1:ncycle, j in 1:s.M
        p = w.cycle[c]
        for d in 1:s.dim
            w.point[d] = wrap(s.r[d, j, p] + w.shift[d], s.L)
        end
        v = potential(s.potential, w.point)
        w.pot_cycle[j, c] = v
        logratio -= s.τ * (v - s.pot[j, p])
    end
    if interacting(s.interaction)
        δ = sqrt(sum(abs2, w.shift))
        @inbounds for c in 1:ncycle, q in 1:s.N
            p = w.cycle[c]
            (w.incycle[q] || apart(s, p, q, δ)) && continue
            for j in 1:s.M
                p′, j′ = successor(s, p, j)
                q′, _ = successor(s, q, j)
                a, a′ = view(s.r, :, j, p), view(s.r, :, j′, p′)
                b, b′ = view(s.r, :, j, q), view(s.r, :, j′, q′)
                logratio += pair_link(s, a, a′, b, b′, w.shift) - pair_link(s, a, a′, b, b′)
            end
        end
    end

    accepted = metropolis(rng, logratio)
    @inbounds for c in 1:ncycle
        p = w.cycle[c]
        w.incycle[p] = false
        accepted && shift_worldline!(s, p, w.shift, view(w.pot_cycle, :, c))
    end
    return accepted
end

function tune!(move::CenterOfMass, s::System)
    window_full(move.stats) || return nothing
    rate = window_rate!(move.stats)
    rate < 0.4 && (move.step *= 0.9)
    rate > 0.6 && (move.step *= 1.1)
    move.step = clamp(move.step, 1.0e-3 * s.L, s.L)
    return nothing
end

"""
    Reshape(slices)

Regrows the interior of a window of `m` links, `m` uniform in 2..slices (at most M-1),
starting at a uniformly chosen bead and following the permutation across slice M. The
interior is sampled exactly from the free-particle bridge ([`levy_bridge!`](@ref)), so the
kinetic action cancels against the proposal and the acceptance is
exp(-τ ΔΣV + ΔΣ ln ρ_pair) over the window. Tuned towards 60–80 % acceptance.
"""
mutable struct Reshape <: MonteCarloMove
    slices::Int
    const stats::MoveStats
end

Reshape(slices::Integer) = Reshape(Int(slices), MoveStats())

function attempt!(move::Reshape, s::System)
    rng, w = s.rng, s.work
    m = rand(rng, 2:clamp(move.slices, 2, s.M - 1))
    p0 = rand(rng, 1:s.N)
    j0 = rand(rng, 1:s.M)
    old, new = w.old_a, w.bridge_a
    gather_chain!(old, s, p0, j0, m)
    propose_bridge!(s, new, view(old, :, 1), view(old, :, m + 1), m)

    logratio = interior_potential_change!(w.pot_a, s, new, p0, j0, m)
    if interacting(s.interaction)
        centre = view(old, :, 1)
        mark_near!(s, centre, max(window_radius(s, centre, new, m), window_radius(s, centre, old, m)))
        for i in 1:m
            p, j = chain_bead(s, p0, j0 + i - 1)
            logratio += pair_sum(s, view(new, :, i), view(new, :, i + 1), j, p, 0) -
                pair_sum(s, view(old, :, i), view(old, :, i + 1), j, p, 0)
        end
    end

    accepted = metropolis(rng, logratio)
    accepted && write_chain!(s, new, w.pot_a, p0, j0, m)
    return accepted
end

function tune!(move::Reshape, s::System)
    window_full(move.stats) || return nothing
    rate = window_rate!(move.stats)
    rate < 0.6 && (move.slices -= 1)
    rate > 0.8 && (move.slices += 1)
    move.slices = clamp(move.slices, 2, s.M - 1)
    return nothing
end

"""
    Swap(slices)

Permutation move. Choose particle n₁ and slice j₀ uniformly; with m = slices links
(at most M-1) and Eₖ the bead `m` slices further along particle k's chain, pick n₂ with
probability w(n₁, n₂)/Σ(n₁), where w(n₁, k) = ρ₀(x_{n₁}(j₀), Eₖ; mτ) ρ₀(xₖ(j₀), E_{n₁}; mτ)
and Σ(n₁) = Σₖ w(n₁, k). Both windows are regrown as free bridges onto each other's end
points and the permutation is exchanged. Detailed balance then requires the acceptance
min(1, Σ(n₁)/Σ′(n₁) · exp(-τ ΔΣV + ΔΣ ln ρ_pair)), with Σ′ evaluated in the new configuration.
Choosing n₂ = n₁ is a rejected attempt. Not tuned.
"""
struct Swap <: MonteCarloMove
    slices::Int
    stats::MoveStats
end

Swap(slices::Integer) = Swap(Int(slices), MoveStats())

tune!(::Swap, ::System) = nothing

function chain_end(s::System, k::Int, jm::Int)
    p, j = chain_bead(s, k, jm)
    return view(s.r, :, j, p)
end

function attempt!(move::Swap, s::System)
    s.N >= 2 || return false
    rng, w = s.rng, s.work
    m = clamp(move.slices, 2, s.M - 1)
    n1 = rand(rng, 1:s.N)
    j0 = rand(rng, 1:s.M)
    jm = j0 + m
    t = m * s.τ
    x1, E1 = view(s.r, :, j0, n1), chain_end(s, n1, jm)

    # forward weights and n₂
    for k in 1:s.N
        w.logweights[k] = free_log_propagator(s, x1, chain_end(s, k, jm), t) +
            free_log_propagator(s, view(s.r, :, j0, k), E1, t)
    end
    maxw, total = shifted_total(w.logweights)
    u = rand(rng) * total
    n2 = s.N
    acc = 0.0
    for k in 1:s.N
        acc += exp(w.logweights[k] - maxw)
        if u <= acc
            n2 = k
            break
        end
    end
    n2 == n1 && return false
    logΣ = maxw + log(total)

    # Σ′(n₁): in the new configuration chains n₁ and n₂ end at each other's old end points
    E2 = chain_end(s, n2, jm)
    for k in 1:s.N
        Ek = k == n1 ? E2 : (k == n2 ? E1 : chain_end(s, k, jm))
        w.logweights[k] = free_log_propagator(s, x1, Ek, t) + free_log_propagator(s, view(s.r, :, j0, k), E2, t)
    end
    maxw′, total′ = shifted_total(w.logweights)
    logΣ′ = maxw′ + log(total′)

    oldA, oldB = gather_chain!(w.old_a, s, n1, j0, m), gather_chain!(w.old_b, s, n2, j0, m)
    newA = propose_bridge!(s, w.bridge_a, view(oldA, :, 1), view(oldB, :, m + 1), m)
    newB = propose_bridge!(s, w.bridge_b, view(oldB, :, 1), view(oldA, :, m + 1), m)

    logratio = logΣ - logΣ′ + interior_potential_change!(w.pot_a, s, newA, n1, j0, m) +
        interior_potential_change!(w.pot_b, s, newB, n2, j0, m)
    if interacting(s.interaction)
        centre = view(oldA, :, 1)
        R = max(
            window_radius(s, centre, newA, m), window_radius(s, centre, oldA, m),
            window_radius(s, centre, newB, m), window_radius(s, centre, oldB, m),
        )
        mark_near!(s, centre, R)
        for i in 1:m
            pa, j = chain_bead(s, n1, j0 + i - 1)
            pb, _ = chain_bead(s, n2, j0 + i - 1)
            a, a′ = view(newA, :, i), view(newA, :, i + 1)
            b, b′ = view(newB, :, i), view(newB, :, i + 1)
            oa, oa′ = view(oldA, :, i), view(oldA, :, i + 1)
            ob, ob′ = view(oldB, :, i), view(oldB, :, i + 1)
            logratio += pair_sum(s, a, a′, j, pa, pb) + pair_sum(s, b, b′, j, pa, pb) +
                pair_link(s, a, a′, b, b′) -
                pair_sum(s, oa, oa′, j, pa, pb) - pair_sum(s, ob, ob′, j, pa, pb) -
                pair_link(s, oa, oa′, ob, ob′)
        end
    end

    metropolis(rng, logratio) || return false
    # chains n₁ and n₂ continue along each other's old tails from the end bead onward
    exchange_tails!(s, n1, n2, jm)
    write_chain!(s, newA, w.pot_a, n1, j0, m)
    write_chain!(s, newB, w.pot_b, n2, j0, m)
    return true
end

# ---------------------------------------------------------------------------------------------

@inline function step!(move::MonteCarloMove, s::System, tune::Bool)
    record!(move.stats, attempt!(move, s))
    tune && tune!(move, s)
    return nothing
end

@inline select_and_step!(::Tuple{}, ::Tuple{}, u::Float64, s::System, tune::Bool) = nothing
@inline function select_and_step!(moves::Tuple, cumulative::Tuple, u::Float64, s::System, tune::Bool)
    if u <= first(cumulative) || length(moves) == 1
        step!(first(moves), s, tune)
    else
        select_and_step!(Base.tail(moves), Base.tail(cumulative), u, s, tune)
    end
    return nothing
end

function cumulative_weights(moves::Tuple, weights::Tuple)
    length(weights) == length(moves) || throw(ArgumentError("need one weight per move"))
    all(w -> w >= 0, weights) && sum(weights) > 0 || throw(ArgumentError("weights must be non-negative and not all zero"))
    c = accumulate(+, map(Float64, weights))
    return map(x -> x / last(c), c)
end

measure_all!(::Tuple{}, ::System) = nothing
function measure_all!(measurements::Tuple, s::System)
    measure!(first(measurements), s)
    return measure_all!(Base.tail(measurements), s)
end

function sweep!(s::System, moves::Tuple, cumulative::Tuple, nsteps::Int, measurements::Tuple, every::Int, tune::Bool)
    for step in 1:nsteps
        select_and_step!(moves, cumulative, rand(s.rng), s, tune)
        step % every == 0 && measure_all!(measurements, s)
    end
    return s
end

"""
    thermalise!(s, moves::Tuple, nsteps; weights = ones)

Apply `nsteps` moves, each chosen with probability proportional to its weight, tuning move
sizes as they go. Take no measurements.
"""
function thermalise!(s::System, moves::Tuple, nsteps::Integer; weights::Tuple = map(_ -> 1.0, moves))
    return sweep!(s, moves, cumulative_weights(moves, weights), Int(nsteps), (), typemax(Int), true)
end

"""
    run!(s, moves::Tuple, nsteps, measurements::Tuple; every = 10, weights = ones)

Apply `nsteps` moves with frozen move sizes and call every measurement after each `every`
moves.
"""
function run!(
        s::System, moves::Tuple, nsteps::Integer, measurements::Tuple;
        every::Integer = 10, weights::Tuple = map(_ -> 1.0, moves),
    )
    every >= 1 || throw(ArgumentError("every must be positive"))
    return sweep!(s, moves, cumulative_weights(moves, weights), Int(nsteps), measurements, Int(every), false)
end
