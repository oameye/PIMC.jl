# Exact finite-M references on a ring by the transfer matrix on a grid, with the link of the
# torus propagator.
#
# The sampled weight of a closed path is Π_j ρ_T(x_j, x_{j+1}; τ) exp(-τ V(x_j)), with ρ_T the
# free propagator of the ring, the Gaussian summed over the periodic images of the link
# (docs/derivations.md §1), so Z_M = Tr T^M with
#
#     T(x, y) = e^{-τV(x)/2} ρ_T(x, y; τ) e^{-τV(y)/2}.
#
# Two particles on a ring are one point (x₁, x₂) of a two-dimensional torus. Their primitive
# pair action -τ(U(r) + U(r′))/2 per link, with r the minimum-image separation, is a potential
# U(r) of that point, a function of the wrapped positions alone, so it enters T as V does.
# For bosons the path may also close onto the swapped point, which adds Tr(S T^M) with S the
# exchange of the two coordinates; S commutes with T.
#
# The energy is the one `ThermodynamicEnergy` measures, -∂ ln Z/∂β at fixed M:
#
#     E = -Tr(S′ T^{M-1} ∂_τT)/Tr(S′ T^M),   S′ = 1 (+ S for bosons),
#     ∂_τT = -(V T + T V)/2 + e^{-τV/2} (∂_τρ_T) e^{-τV/2},
#     ∂_τρ_T(Δ) = Σₙ ρ₀(Δ + nL) (-1/2τ + (Δ + nL)²/4λτ²) per coordinate.
#
# On a grid of n points per coordinate the integrals become sums. The integrand is smooth
# and periodic where it has weight, so the sums converge faster than any power of the spacing
# once it is well below the widths of the link and of the bead distribution.
using LinearAlgebra: Diagonal, dot, kron

"""Cell-centred grid of `n` points on [-L/2, L/2)."""
grid_axis(L, n) = range(-L / 2 + L / 2n; step = L / n, length = n)

"""Minimum-image representative of a coordinate difference on a ring of length `L`."""
ring_separation(r, L) = r - L * round(r / L)

# One coordinate of the link: ρ_T times the grid spacing, and its τ derivative. Images
# beyond `reach` have a weight below the smallest Float64.
function link_matrices(L, λ, τ, n)
    x = grid_axis(L, n)
    reach = ceil(Int, 0.5 + sqrt(2800 * λ * τ) / L)
    K, dK = zeros(n, n), zeros(n, n)
    for j in 1:n, i in 1:n, image in (-reach):reach
        Δ = x[i] - x[j] + image * L
        ρ = exp(-Δ^2 / (4λ * τ)) / sqrt(4π * λ * τ) * step(x)
        K[i, j] += ρ
        dK[i, j] += ρ * (-1 / 2τ + Δ^2 / (4λ * τ^2))
    end
    return K, dK
end

"""
    particle_on_ring(V, L, λ, τ, M; n) -> energy

Exact energy of one particle on a ring of length `L` with the potential `V(x)` of its
wrapped coordinate, at `M` beads of time step `τ`, on a grid of `n` points.
"""
function particle_on_ring(V, L, λ, τ, M; n)
    x = grid_axis(L, n)
    K, dK = link_matrices(L, λ, τ, n)
    v = V.(x)
    D = Diagonal(exp.(-τ / 2 .* v))
    T = D * K * D
    dT = D * dK * D - (Diagonal(v) * T + T * Diagonal(v)) / 2
    P = T^(M - 1)
    return -dot(P, dT) / dot(P, T)
end

"""
    pair_on_ring(V, U, L, λ, τ, M; n, bosons) -> (; energy, r2, exchange)

Two particles on a ring of length `L`, each in the potential `V(x)` of its wrapped
coordinate, with the pair potential `U(r)` of their minimum-image separation in the
primitive action: exact energy, mean square separation per slice and probability of the
exchanged permutation. U of the minimum image has a cusp at r = L/2, through which the grid
sums converge as h² only; the result is extrapolated in h² from grids of `n` and `3n/2`
points per coordinate (for κr²/2 on L = 2 at τ = 1/4, n = 32 is then within 1e-7).
"""
function pair_on_ring(V, U, L, λ, τ, M; n, bosons::Bool)
    iseven(n) || throw(ArgumentError("n must be even"))
    coarse, fine = pair_on_grid(V, U, L, λ, τ, M, n, bosons), pair_on_grid(V, U, L, λ, τ, M, 3n ÷ 2, bosons)
    return map((a, b) -> (9b - 4a) / 5, coarse, fine)
end

function pair_on_grid(V, U, L, λ, τ, M, n, bosons)
    x = grid_axis(L, n)
    k, dk = link_matrices(L, λ, τ, n)
    # column-major: the first coordinate runs fastest, as in `kron(second, first)`
    K, dK = kron(k, k), kron(dk, k) + kron(k, dk)
    v = [V(a) + V(b) + U(ring_separation(a - b, L)) for b in x for a in x]
    rr = [ring_separation(a - b, L)^2 for b in x for a in x]
    D = Diagonal(exp.(-τ / 2 .* v))
    T = D * K * D
    dT = D * dK * D - (Diagonal(v) * T + T * Diagonal(v)) / 2
    P = T^(M - 1)
    swap = vec(permutedims(reshape(1:(n^2), n, n)))          # index of (x₂, x₁)
    S = bosons ? P[swap, :] : zero(P)                         # S T^{M-1}
    Z1, ZS = dot(P, T), dot(S, T)
    weight = vec(sum(P .* T; dims = 2)) .+ vec(sum(S .* T; dims = 2))
    return (; energy = -(dot(P, dT) + dot(S, dT)) / (Z1 + ZS), r2 = dot(weight, rr) / (Z1 + ZS), exchange = ZS / (Z1 + ZS))
end
