# Periodic box [-L/2, L/2)^dim of side L, and free-particle bridges.

"""Map a coordinate into the periodic interval [-L/2, L/2)."""
@inline wrap(x::Float64, L::Float64) = x - L * floor((x + L / 2) / L)

"""Minimum-image representative of a coordinate difference."""
@inline min_image(dx::Float64, L::Float64) = dx - L * round(dx / L)

"""Squared minimum-image distance |x - y|² between two points of the box."""
@inline function squared_distance(x::AbstractVector{Float64}, y::AbstractVector{Float64}, L::Float64)
    rr = 0.0
    @inbounds for d in eachindex(x, y) # bounds: eachindex checks that x and y share their axes
        rr += min_image(x[d] - y[d], L)^2
    end
    return rr
end

"""Zero displacement, for links whose first particle is not shifted."""
struct NoShift end
Base.getindex(::NoShift, ::Int) = 0.0

"""
Geometry of one pair link: particle A goes a → a′ and particle B goes b → b′ over one time
step, with A displaced by `δ`. Returns (|r|², |r′|², |r - r′|²) for the minimum-image
separations r = a + δ - b and r′ = a′ + δ - b′, the arguments of every pair action.
"""
@inline function link_geometry(
        a::AbstractVector{Float64}, a′::AbstractVector{Float64}, b::AbstractVector{Float64},
        b′::AbstractVector{Float64}, δ, L::Float64,
    )
    rr, rr′, dd = 0.0, 0.0, 0.0
    δ isa NoShift || checkbounds(δ, eachindex(a))
    # bounds: eachindex checks that the four points share their axes, and δ covers them
    @inbounds for d in eachindex(a, a′, b, b′)
        r = min_image(a[d] + δ[d] - b[d], L)
        r′ = min_image(a′[d] + δ[d] - b′[d], L)
        rr += r^2
        rr′ += r′^2
        dd += (r - r′)^2
    end
    return rr, rr′, dd
end

"""Largest minimum-image distance from `centre` to a column of `points`."""
function max_distance(points::AbstractMatrix{Float64}, centre::AbstractVector{Float64}, L::Float64)
    R = 0.0
    @inbounds for i in axes(points, 2) # bounds: i runs over the columns of points
        R = max(R, sqrt(squared_distance(view(points, :, i), centre, L)))
    end
    return R
end

"""
Free random walk from column 1 of `walk`: each further column is the previous one plus a
Gaussian step of variance 2λτ per coordinate, the product of free propagators ρ₀(·, ·; τ).
The walk is built in unwrapped coordinates and then wrapped into the box.
"""
function free_walk!(rng::AbstractRNG, walk::AbstractMatrix{Float64}, L::Float64, τ::Float64, λ::Float64)
    Base.require_one_based_indexing(walk)
    σ = sqrt(2λ * τ)
    for i in 2:size(walk, 2), d in axes(walk, 1)
        walk[d, i] = walk[d, i - 1] + σ * randn(rng)
    end
    for i in 2:size(walk, 2), d in axes(walk, 1)
        walk[d, i] = wrap(walk[d, i], L)
    end
    return walk
end

"""
    levy_bridge!(rng, bridge, L, τ, λ)

Sample the interior columns of `bridge` (`dim × (m+1)`) as a free-particle Brownian bridge
between its first and last columns, exactly from the product of free propagators
ρ₀(x, x′; τ) ∝ exp(-|x - x′|²/4λτ). The last column is first moved to the minimum image of
the first, the bridge is built in unwrapped coordinates, and all columns are then wrapped
back into the box.
"""
function levy_bridge!(rng::AbstractRNG, bridge::AbstractMatrix{Float64}, L::Float64, τ::Float64, λ::Float64)
    Base.require_one_based_indexing(bridge)
    dim, npoints = size(bridge)
    npoints >= 2 || throw(ArgumentError("a bridge needs its two end points"))
    # bounds: in all three loops d ∈ 1:dim and i ∈ 1:npoints on a one-based dim × npoints matrix
    @inbounds for d in 1:dim
        bridge[d, npoints] = bridge[d, 1] + min_image(bridge[d, npoints] - bridge[d, 1], L)
    end
    @inbounds for i in 2:(npoints - 1) # bounds: see above
        # K links remain from point i-1 to the end: mean ((K-1) xᵢ₋₁ + x_end)/K, variance 2λτ (K-1)/K
        K = npoints - i + 1
        α = (K - 1) / K
        σ = sqrt(2λ * τ * α)
        for d in 1:dim
            bridge[d, i] = α * bridge[d, i - 1] + (1 - α) * bridge[d, npoints] + σ * randn(rng)
        end
    end
    @inbounds for i in 1:npoints, d in 1:dim # bounds: see above
        bridge[d, i] = wrap(bridge[d, i], L)
    end
    return bridge
end
