# Pair pruning. Every bead of worldline p lies within torus distance radius[p] of its centre
# bead (maintained by refresh_bounds! in system.jl). By the triangle inequality on the torus,
# two bead sets whose centres are farther apart than the sum of their radii plus the
# interaction range have no pair within range. Every link of p against q then starts out of
# range (the link from slice M ends on the next particle of the permutation, which the bounds
# do not cover, but its start is bounded), so by the interaction_range contract (zero when
# either end is beyond R) its pair action is exactly zero and can be skipped.

# The relative margin covers rounding in the bound; skipped terms must be exact zeros.
@inline beyond_range(s::System, gap::Float64) = gap > interaction_range(s.interaction) * (1 + 1.0e-9)

@inline torus_distance(s::System, x::AbstractVector{Float64}, y::AbstractVector{Float64}) =
    sqrt(squared_distance(x, y, s.L))

"""Whether worldlines p and q, with p displaced by at most `δ`, cannot interact."""
@inline function apart(s::System, p::Int, q::Int, δ::Float64)
    pruned(s) || return false   # an infinite range never prunes; skip the distance
    jc = centre_slice(s)
    gap = torus_distance(s, view(s.r, :, jc, p), view(s.r, :, jc, q)) - s.radius[p] - s.radius[q] - δ
    return beyond_range(s, gap)
end

"""
Bound on the change of the torus distance between two beads that one common shift of at most
`step` per coordinate moves. `wrap(x + δ, L)` with |x| ≤ L/2 and |δ| ≤ step rounds each
coordinate by at most 1.5 units in the last place of L + step: half a unit for x + δ, half for
the period L k it subtracts (|L k| ≤ L + step, and the difference is then exact), half for
the period it may add back. The separation of two shifted beads changes by at most 3√dim of
them. The bound holds for every step `Displace` accepts, also before `tune!` clamps it to L/2.
"""
shift_rounding(s::System, step::Float64) = 4 * sqrt(s.dim) * eps(s.L + step)

"""Largest torus distance from `centre` to the first `m + 1` columns of `window`."""
window_radius(s::System, centre::AbstractVector{Float64}, m::Int, window::AbstractMatrix{Float64}) =
    max_distance(view(window, :, 1:(m + 1)), centre, s.L)

# The windows a move marks: one (a regrown gap, or the links a worm removes), an old and a
# new one (Reshape, Swap), or two of each (Permute). A system that does not prune keeps the
# identity list and sets its length to N. The radius is computed after that check, so such a
# system does not measure its windows.
function mark_near!(s::System, centre::AbstractVector{Float64}, m::Int, a::AbstractMatrix{Float64})
    pruned(s) || return mark_all!(s)
    return mark_within!(s, centre, window_radius(s, centre, m, a))
end
function mark_near!(s::System, centre::AbstractVector{Float64}, m::Int, a::AbstractMatrix{Float64}, b::AbstractMatrix{Float64})
    pruned(s) || return mark_all!(s)
    return mark_within!(s, centre, max(window_radius(s, centre, m, a), window_radius(s, centre, m, b)))
end
function mark_near!(
        s::System, centre::AbstractVector{Float64}, m::Int,
        a::AbstractMatrix{Float64}, b::AbstractMatrix{Float64}, c::AbstractMatrix{Float64}, d::AbstractMatrix{Float64},
    )
    pruned(s) || return mark_all!(s)
    R = max(window_radius(s, centre, m, a), window_radius(s, centre, m, b), window_radius(s, centre, m, c), window_radius(s, centre, m, d))
    return mark_within!(s, centre, R)
end

"""Every particle is near: `work.near` holds the identity when pairs are not pruned."""
function mark_all!(s::System)
    s.work.nnear[] = nparticles(s)
    return nothing
end

"""
List in `s.work.near`, in ascending order, the particles that may interact with a window of
beads that lies within distance `R` of `centre`, old and new positions included. Every pair
action that a move reads or writes for a particle outside the list is an exact zero, so the
moves sum over the list and `commit_pairs!` writes it alone: the sums keep the order and the
nonzero terms of a scan over all particles, and are bit-identical to it.
"""
function mark_within!(s::System, centre::AbstractVector{Float64}, R::Float64)
    jc = centre_slice(s)
    n = 0
    # bounds: q ∈ 1:N, jc = (M + 1) ÷ 2 ∈ 1:M and n ≤ q, System shape invariant
    @inbounds for q in 1:nparticles(s)
        gap = torus_distance(s, centre, view(s.r, :, jc, q)) - R - s.radius[q]
        beyond_range(s, gap) && continue
        n += 1
        s.work.near[n] = q
    end
    s.work.nnear[] = n
    return nothing
end
