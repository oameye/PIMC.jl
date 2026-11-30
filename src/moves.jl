"""
    MonteCarloMove

A Metropolis–Hastings update of a [`System`](@ref). Moves are passed to [`thermalise!`](@ref)
and [`run!`](@ref) as a tuple, so selection is statically dispatched. Each move counts its
attempts and acceptances; during thermalisation it tunes its size towards a target
acceptance window, and during measurement its size is frozen.
"""
abstract type MonteCarloMove end

const TUNE_EVERY = 100

"""Fraction of accepted attempts since construction."""
acceptance_ratio(m::MonteCarloMove) = m.attempted == 0 ? 0.0 : m.accepted / m.attempted

"""Number of attempts since construction."""
attempts(m::MonteCarloMove) = m.attempted

function record!(m::MonteCarloMove, accepted::Bool)
    m.attempted += 1
    m.window_attempted += 1
    if accepted
        m.accepted += 1
        m.window_accepted += 1
    end
    return nothing
end

function window_rate!(m::MonteCarloMove)
    rate = m.window_accepted / m.window_attempted
    m.window_attempted = 0
    m.window_accepted = 0
    return rate
end

@inline metropolis(rng::AbstractRNG, logratio::Float64) = logratio >= 0 || rand(rng) < exp(logratio)

# ---------------------------------------------------------------------------------------------
# Action pieces. All take bead positions as vectors and the system for L, τ, λ.

"""ln of the free propagator ρ₀(x, y; t) up to normalisation: -|x - y|²/4λt (minimum image)."""
@inline function free_log_propagator(s::System, x::AbstractVector{Float64}, y::AbstractVector{Float64}, t::Float64)
    rr = 0.0
    @inbounds for d in 1:s.dim
        rr += min_image(x[d] - y[d], s.L)^2
    end
    return -rr / (4 * s.λ * t)
end

"""Pair action of the link (a → a′) against (b → b′), with a and a′ shifted by `δ`."""
@inline function pair_link(
        s::System, a::AbstractVector{Float64}, a′::AbstractVector{Float64},
        b::AbstractVector{Float64}, b′::AbstractVector{Float64}, δ::AbstractVector{Float64}, shifted::Bool,
    )
    rr, rr′, dd = 0.0, 0.0, 0.0
    @inbounds for d in 1:s.dim
        off = shifted ? δ[d] : 0.0
        r = min_image(a[d] + off - b[d], s.L)
        r′ = min_image(a′[d] + off - b′[d], s.L)
        rr += r^2
        rr′ += r′^2
        dd += (r - r′)^2
    end
    return pair_action(s.interaction, rr, rr′, dd, s.τ, s.λ)
end

"""
Pair action of the moving link (a on slice j → a′ on slice j+1) against every particle
except `skip1` and `skip2`, whose own links on slice j are left out, and except particles
that [`mark_near!`](@ref) has found out of range of the moved window.
"""
function pair_sum(s::System, a::AbstractVector{Float64}, a′::AbstractVector{Float64}, j::Int, skip1::Int, skip2::Int)
    total = 0.0
    j′ = j < s.M ? j + 1 : 1
    @inbounds for q in 1:s.N
        (q == skip1 || q == skip2 || !s.work.near[q]) && continue
        q′ = j < s.M ? q : s.next[q]
        total += pair_link(s, a, a′, view(s.r, :, j, q), view(s.r, :, j′, q′), s.work.shift, false)
    end
    return total
end

"""Largest torus distance from `centre` to the first `m + 1` columns of `window`."""
function window_radius(s::System, centre::AbstractVector{Float64}, window::Matrix{Float64}, m::Int)
    R = 0.0
    for i in 1:(m + 1)
        R = max(R, torus_distance(s, view(window, :, i), centre))
    end
    return R
end

"""
Mark which particles may interact with a window of beads that lies within distance `R` of
`centre`, old and new positions included. Without a finite interaction range all are near.
"""
function mark_near!(s::System, centre::AbstractVector{Float64}, R::Float64)
    pruned(s) || return nothing
    jc = centre_slice(s)
    @inbounds for q in 1:s.N
        gap = torus_distance(s, centre, view(s.r, :, jc, q)) - R - s.radius[q]
        s.work.near[q] = !beyond_range(s, gap)
    end
    return nothing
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

function write_interior!(s::System, buffer::Matrix{Float64}, pot::Vector{Float64}, p0::Int, j0::Int, m::Int)
    @inbounds for i in 1:(m - 1)
        p, j = chain_bead(s, p0, j0 + i)
        for d in 1:s.dim
            s.r[d, j, p] = buffer[d, i + 1]
        end
        s.pot[j, p] = pot[i + 1]
    end
    return nothing
end

function sample_bridge!(s::System, bridge::Matrix{Float64}, old::Matrix{Float64}, m::Int)
    @inbounds for d in 1:s.dim
        bridge[d, 1] = old[d, 1]
        bridge[d, m + 1] = old[d, m + 1]
    end
    sample_bridge!(s.rng, bridge, m + 1, s.L, s.λ, s.τ)
    @inbounds for d in 1:s.dim      # keep the fixed end bit-identical to the stored bead
        bridge[d, m + 1] = old[d, m + 1]
    end
    return bridge
end

"""
Change of the potential action -τ Σ V over the interior beads 2..m of the chain starting at
particle `p0`, slice `j0`, when they move to the columns of `new`. The new values are stored
in `pot` for [`write_interior!`](@ref); the old ones come from the system's cache.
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
    attempted::Int
    accepted::Int
    window_attempted::Int
    window_accepted::Int
end

CenterOfMass(step::Real) = CenterOfMass(Float64(step), 0, 0, 0, 0)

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
                q′ = j < s.M ? q : s.next[q]
                a, a′ = view(s.r, :, j, p), view(s.r, :, j′, p′)
                b, b′ = view(s.r, :, j, q), view(s.r, :, j′, q′)
                logratio += pair_link(s, a, a′, b, b′, w.shift, true) - pair_link(s, a, a′, b, b′, w.shift, false)
            end
        end
    end

    accepted = metropolis(rng, logratio)
    @inbounds for c in 1:ncycle
        p = w.cycle[c]
        w.incycle[p] = false
        if accepted
            for j in 1:s.M
                for d in 1:s.dim
                    s.r[d, j, p] = wrap(s.r[d, j, p] + w.shift[d], s.L)
                end
                s.pot[j, p] = w.pot_cycle[j, c]
            end
            update_bounds!(s, p)
        end
    end
    return accepted
end

function tune!(move::CenterOfMass, s::System)
    move.window_attempted >= TUNE_EVERY || return nothing
    rate = window_rate!(move)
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
    attempted::Int
    accepted::Int
    window_attempted::Int
    window_accepted::Int
end

Reshape(slices::Integer) = Reshape(Int(slices), 0, 0, 0, 0)

function attempt!(move::Reshape, s::System)
    rng, w = s.rng, s.work
    m = rand(rng, 2:clamp(move.slices, 2, s.M - 1))
    p0 = rand(rng, 1:s.N)
    j0 = rand(rng, 1:s.M)
    old, new = w.old_a, w.bridge_a
    gather_chain!(old, s, p0, j0, m)
    sample_bridge!(s, new, old, m)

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
    if accepted
        write_interior!(s, new, w.pot_a, p0, j0, m)
        update_bounds!(s, p0)
        s.next[p0] == p0 || update_bounds!(s, s.next[p0])
    end
    return accepted
end

function tune!(move::Reshape, s::System)
    move.window_attempted >= TUNE_EVERY || return nothing
    rate = window_rate!(move)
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
mutable struct Swap <: MonteCarloMove
    slices::Int
    attempted::Int
    accepted::Int
    window_attempted::Int
    window_accepted::Int
end

Swap(slices::Integer) = Swap(Int(slices), 0, 0, 0, 0)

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
    maxw = -Inf
    for k in 1:s.N
        lw = free_log_propagator(s, x1, chain_end(s, k, jm), t) + free_log_propagator(s, view(s.r, :, j0, k), E1, t)
        w.logweights[k] = lw
        maxw = max(maxw, lw)
    end
    total = 0.0
    for k in 1:s.N
        total += exp(w.logweights[k] - maxw)
    end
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
    maxw′ = -Inf
    for k in 1:s.N
        Ek = k == n1 ? E2 : (k == n2 ? E1 : chain_end(s, k, jm))
        lw = free_log_propagator(s, x1, Ek, t) + free_log_propagator(s, view(s.r, :, j0, k), E2, t)
        w.logweights[k] = lw
        maxw′ = max(maxw′, lw)
    end
    total′ = 0.0
    for k in 1:s.N
        total′ += exp(w.logweights[k] - maxw′)
    end
    logΣ′ = maxw′ + log(total′)

    oldA, oldB = gather_chain!(w.old_a, s, n1, j0, m), gather_chain!(w.old_b, s, n2, j0, m)
    newA, newB = w.bridge_a, w.bridge_b
    for d in 1:s.dim
        newA[d, 1], newA[d, m + 1] = oldA[d, 1], oldB[d, m + 1]
        newB[d, 1], newB[d, m + 1] = oldB[d, 1], oldA[d, m + 1]
    end
    sample_bridge!(rng, newA, m + 1, s.L, s.λ, s.τ)
    sample_bridge!(rng, newB, m + 1, s.L, s.λ, s.τ)
    for d in 1:s.dim
        newA[d, m + 1], newB[d, m + 1] = oldB[d, m + 1], oldA[d, m + 1]
    end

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
                pair_link(s, a, a′, b, b′, w.shift, false) -
                pair_sum(s, oa, oa′, j, pa, pb) - pair_sum(s, ob, ob′, j, pa, pb) -
                pair_link(s, oa, oa′, ob, ob′, w.shift, false)
        end
    end

    metropolis(rng, logratio) || return false
    if jm <= s.M
        # exchange the tails from the end bead onward, then the permutation
        @inbounds for j in jm:s.M
            for d in 1:s.dim
                s.r[d, j, n1], s.r[d, j, n2] = s.r[d, j, n2], s.r[d, j, n1]
            end
            s.pot[j, n1], s.pot[j, n2] = s.pot[j, n2], s.pot[j, n1]
        end
    end
    s.next[n1], s.next[n2] = s.next[n2], s.next[n1]
    write_interior!(s, newA, w.pot_a, n1, j0, m)
    write_interior!(s, newB, w.pot_b, n2, j0, m)
    for p in (n1, n2, s.next[n1], s.next[n2])
        update_bounds!(s, p)
    end
    return true
end

# ---------------------------------------------------------------------------------------------

@inline function step!(move::MonteCarloMove, s::System, tune::Bool)
    record!(move, attempt!(move, s))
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
