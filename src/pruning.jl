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
    jc = centre_slice(s)
    gap = torus_distance(s, view(s.r, :, jc, p), view(s.r, :, jc, q)) - s.radius[p] - s.radius[q] - δ
    return beyond_range(s, gap)
end

"""Largest torus distance from `centre` to the first `m + 1` columns of the windows."""
window_radius(s::System, centre::AbstractVector{Float64}, m::Int, window::Matrix{Float64}) =
    max_distance(view(window, :, 1:(m + 1)), centre, s.L)
window_radius(s::System, centre::AbstractVector{Float64}, m::Int, window::Matrix{Float64}, more::Matrix{Float64}...) =
    max(window_radius(s, centre, m, window), window_radius(s, centre, m, more...))

"""
Mark in `s.work.near` which particles may interact with the first `m + 1` columns of
`windows`, the old and new positions of a window of beads around `centre`. Without pruning
all stay near, and the radius of the windows is not computed.
"""
function mark_near!(s::System, centre::AbstractVector{Float64}, m::Int, windows::Matrix{Float64}...)
    pruned(s) || return nothing
    R = window_radius(s, centre, m, windows...)
    jc = centre_slice(s)
    # bounds: q ∈ 1:N, jc = (M + 1) ÷ 2 ∈ 1:M, System shape invariant
    @inbounds for q in 1:s.N
        gap = torus_distance(s, centre, view(s.r, :, jc, q)) - R - s.radius[q]
        s.work.near[q] = !beyond_range(s, gap)
    end
    return nothing
end
