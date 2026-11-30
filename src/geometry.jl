# Periodic box [-L, L)^dim and free-particle bridges.

"""Map a coordinate into the periodic interval [-L, L)."""
@inline wrap(x::Float64, L::Float64) = x - 2L * floor((x + L) / (2L))

"""Minimum-image representative of a coordinate difference."""
@inline min_image(dx::Float64, L::Float64) = dx - 2L * round(dx / (2L))

"""
    levy_bridge!(rng, bridge, L, λ, τ)

Sample the interior columns of `bridge` (`dim × (m+1)`) as a free-particle Brownian bridge
between its first and last columns, exactly from the product of free propagators
ρ₀(x, x′; τ) ∝ exp(-|x - x′|²/4λτ). The last column is first moved to the minimum image of
the first, the bridge is built in unwrapped coordinates, and all columns are then wrapped
back into the box.
"""
levy_bridge!(rng::AbstractRNG, bridge::Matrix{Float64}, L::Float64, λ::Float64, τ::Float64) =
    sample_bridge!(rng, bridge, size(bridge, 2), L, λ, τ)

# Bridge over the first `npoints` columns of a preallocated buffer.
function sample_bridge!(rng::AbstractRNG, bridge::Matrix{Float64}, npoints::Int, L::Float64, λ::Float64, τ::Float64)
    dim = size(bridge, 1)
    @inbounds for d in 1:dim
        bridge[d, npoints] = bridge[d, 1] + min_image(bridge[d, npoints] - bridge[d, 1], L)
    end
    @inbounds for i in 2:(npoints - 1)
        # K links remain from point i-1 to the end: mean ((K-1) xᵢ₋₁ + x_end)/K, variance 2λτ (K-1)/K
        K = npoints - i + 1
        α = (K - 1) / K
        σ = sqrt(2λ * τ * α)
        for d in 1:dim
            bridge[d, i] = α * bridge[d, i - 1] + (1 - α) * bridge[d, npoints] + σ * randn(rng)
        end
    end
    @inbounds for i in 1:npoints, d in 1:dim
        bridge[d, i] = wrap(bridge[d, i], L)
    end
    return bridge
end
