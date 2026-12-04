# Exact finite-M reference for any potential on the torus, by the transfer matrix on a grid.
#
# The sampled weight of one closed path is Π_j ρ_T(x_j, x_{j+1}; τ) exp(-τ V(x_j)) with ρ_T
# the free propagator on the torus, the Gaussian summed over the periodic images of the
# link, so
#
#     Z_M = Tr T^M,   T(x, y) = e^{-τV(x)/2} ρ_T(x, y; τ) e^{-τV(y)/2}.
#
# On a regular grid of n points per coordinate the integrals over the beads become sums. The
# integrand is smooth and periodic, so the sums converge faster than any power of the spacing
# h once h is below the width √(2λτ) of a link; `transfer_matrix` is exact to rounding there.
#
# The energy is the one `ThermodynamicEnergy` measures, -∂ ln Z/∂β at fixed M:
#
#     E = -(1/M) ∂_τ ln Z_M = -Tr(T^{M-1} ∂_τT)/Tr T^M,
#     ∂_τT = -(V T + T V)/2 + e^{-τV/2} (∂_τρ_T) e^{-τV/2},
#     ∂_τρ_T(Δ) = Σₙ ρ₀(Δ + nL) (-1/2τ + (Δ + nL)²/4λτ²) per coordinate,
#
# so the kinetic term of a link is its squared length averaged over the images, as in the
# estimator. When a link cannot reach half the box only the nearest image contributes. The
# sum is exact for a coarse link as well: the free particle then has the energy of the
# momentum sum for every M, which a nearest-image link would miss.
#
# The density of the beads is n(x) = T^M(x, x)/Z_M. T, ∂_τT and T^{M-1} are symmetric, so the
# two traces are the Frobenius products Σ (T^{M-1})ᵢⱼ Tᵢⱼ and Σ (T^{M-1})ᵢⱼ (∂_τT)ᵢⱼ, and
# T^M(xᵢ, xᵢ) is the product of column i of T^{M-1} with column i of T.
#
# The coordinates need not be those of one particle in d dimensions: two distinguishable
# particles on a ring are one point (x₁, x₂) of a two-dimensional torus whose potential is
# V(x₁) + V(x₂) + U(x₁ - x₂), since the primitive pair action is -τ U per slice.
using LinearAlgebra: Diagonal, dot, kron
include(joinpath(@__DIR__, "torus_links.jl"))

# T, ∂_τT and T^{M-1} on the grid, with the grid axis.
function transfer_operators(V, L, λ, τ, M; n, dim)
    x = grid_axis(L, n)
    k, dk = link_matrices(L, λ, τ, n)
    if dim == 1
        K, dK = k, dk
        v = [V([a]) for a in x]
    elseif dim == 2
        # column-major: the first coordinate runs fastest, as in `kron(second, first)`
        K, dK = kron(k, k), kron(dk, k) + kron(k, dk)
        v = [V([a, b]) for b in x for a in x]
    else
        throw(ArgumentError("dim must be 1 or 2"))
    end
    D = Diagonal(exp.(-τ / 2 .* v))
    T = D * K * D
    dT = D * dK * D - (Diagonal(v) * T + T * Diagonal(v)) / 2
    return x, T, dT, transfer_power(T, k, D.diag, M - 1)
end

"""
    transfer_matrix(V, L, λ, τ, M; n, dim) -> (; energy, axis, density)

Exact energy and bead density of one closed path of `M` beads on the torus of side `L` in
`dim` ∈ (1, 2) coordinates, for the potential `V(x::Vector{Float64})` and the primitive
action with time step `τ`. `density` is normalised to integrate to one and is indexed
`density[i₁, i₂]` on `axis`; `n` is the number of grid points per coordinate.
"""
function transfer_matrix(V, L, λ, τ, M; n, dim)
    x, T, dT, P = transfer_operators(V, L, λ, τ, M; n, dim)
    Z = dot(P, T)
    density = [dot(view(P, :, i), view(T, :, i)) for i in axes(T, 2)] ./ (Z * step(x)^dim)
    return (; energy = -dot(P, dT) / Z, axis = x, density = dim == 1 ? density : reshape(density, n, n))
end

"""
    pair_on_ring(V, U, L, λ, τ, M; n, bosons) -> (; energy, r2, exchange)

Two particles on a ring of length `L` in the one-body potential `V(x)` with the pair
potential `U(r)` of their minimum-image separation, in the primitive action: exact energy,
mean square separation and probability of the exchanged permutation. The pair is one point
(x₁, x₂) of a two-dimensional torus with the potential V(x₁) + V(x₂) + U(x₁ - x₂). For
bosons the path may also close onto the swapped point, which adds Tr(S T^M) with S the
exchange of the two coordinates; S commutes with T because that potential is symmetric.
"""
function pair_on_ring(V, U, L, λ, τ, M; n, bosons::Bool)
    separation(x) = (r = x[1] - x[2]; r - L * round(r / L))
    x, T, dT, P = transfer_operators(x -> V(x[1]) + V(x[2]) + U(separation(x)), L, λ, τ, M; n, dim = 2)
    rr = [separation((a, b))^2 for b in x for a in x]
    swap = vec(permutedims(reshape(1:(n^2), n, n)))          # index of (x₂, x₁)
    S = bosons ? view(P, swap, :) : zero(P)                  # S T^{M-1}
    Z1, ZS = dot(P, T), dot(S, T)
    weight = vec(sum(P .* T; dims = 2)) .+ vec(sum(S .* T; dims = 2))
    return (; energy = -(dot(P, dT) + dot(S, dT)) / (Z1 + ZS), r2 = dot(weight, rr) / (Z1 + ZS), exchange = ZS / (Z1 + ZS))
end

"""
    bin_average(density, nbins) -> Array

Average of a grid density over a coarser regular grid of `nbins` per coordinate, which is
what a histogram of `nbins` bins estimates. The band-limited interpolant of the grid values
is integrated over each bin exactly, so the grid need not be commensurate with the bins.
"""
function bin_average(density::AbstractVecOrMat, nbins)
    n = size(density, 1)
    # cell-centred grid in units of the box: x_i = (i - 1/2)/n, bins [(b-1)/nbins, b/nbins]
    modes = (-(n ÷ 2)):((n - 1) ÷ 2)
    F = [cispi(-2 * q * (i - 0.5) / n) / n for q in modes, i in 1:n]             # grid → modes
    B = [
        q == 0 ? 1.0 + 0.0im : (cispi(2 * q * b / nbins) - cispi(2 * q * (b - 1) / nbins)) * nbins / (2π * im * q)
            for b in 1:nbins, q in modes
    ]                                                                              # modes → bins
    A = real.(B * F)
    return density isa AbstractVector ? A * density : A * density * transpose(A)
end

"""
    winding_ladder(V, L, λ, β, M, N; n) -> (; Z, weight, density)

Canonical partition functions `Z[m + 1]` of m = 0..`N` ideal bosons on a ring of length `L`
in the potential `V(x)` of their coordinate, at `M` beads with the primitive action, and for
each m = 1..N on a grid of `n` points the local superfluid weight `weight[m]` and the bead
density of one slice `density[m]`, both multiplied by Z_m (docs/derivations.md §14). With X
the displacement of a link, summed over its periodic images, the twisted links

    T₁(x, y) = e^{-τV(x)/2} Σₙ X ρ₀(X) e^{-τV(y)/2},   T₂ the same with X²,   X = y - x + nL,

give for one cycle of k particles, a ring of kM links, the correlation of its winding with a
link leaving the bead at x,

    G_k(x) = [T₁ Σ_{a=0}^{kM-2} T^a T₁ T^{kM-2-a} + T₂ T^{kM-1}](x, x) :

the first term pairs the link with each other link of the cycle, the second with itself. A
link of one cycle does not correlate with the winding of another, whose mean is zero by path
reversal. In the canonical cycle expansion, Z_m = (1/m) Σ_k Tr(T^{kM}) Z_{m-k}, so
Z_m times the local superfluid weight is (M/2λβ) Σ_k Z_{m-k} G_k(x) and Z_m times the bead
density is Σ_k Z_{m-k} T^{kM}(x, x). Each is a density per grid point: its sum over the grid
is its integral over the ring.
"""
function winding_ladder(V, L, λ, β, M, N; n)
    τ = β / M
    x = grid_axis(L, n)
    reach = ceil(Int, 0.5 + sqrt(2800 * λ * τ) / L)       # as in `link_matrices`
    K0, K1, K2 = zeros(n, n), zeros(n, n), zeros(n, n)
    for j in 1:n, i in 1:n, image in (-reach):reach
        X = x[j] - x[i] + image * L                        # the link from x[i] to x[j]
        ρ = exp(-X^2 / (4λ * τ)) / sqrt(4π * λ * τ) * step(x)
        K0[i, j] += ρ
        K1[i, j] += ρ * X
        K2[i, j] += ρ * X^2
    end
    D = Diagonal(exp.(-τ / 2 .* V.(x)))
    T, T1, T2 = D * K0 * D, D * K1 * D, D * K2 * D
    P = [T^a for a in 0:(N * M)]                           # P[a + 1] = T^a
    Z = zeros(N + 1)                                       # Z[m + 1] = Z_m
    Z[1] = 1.0
    for m in 1:N
        Z[m + 1] = sum(sum(P[k * M + 1][i, i] for i in 1:n) * Z[m - k + 1] for k in 1:m) / m
    end
    function G(k)
        others = sum(P[a + 1] * T1 * P[k * M - 1 - a] for a in 0:(k * M - 2))
        return [dot(view(T1, i, :), view(others, :, i)) + dot(view(T2, i, :), view(P[k * M], :, i)) for i in 1:n]
    end
    Gs = [G(k) for k in 1:N]
    weight = [sum(Z[m - k + 1] .* Gs[k] for k in 1:m) .* (M / (2λ * β)) for m in 1:N]
    density = [sum(Z[m - k + 1] .* [P[k * M + 1][i, i] for i in 1:n] for k in 1:m) for m in 1:N]
    return (; Z, weight, density)
end

"""
    winding_profile(V, L, λ, β, M, N, nbins; n) -> (; fraction, profile)

Exact winding superfluid fraction of `N` ideal bosons on a ring of length `L` in the
potential `V(x)` of their coordinate, at `M` beads with the primitive action, and its local
fraction ρ_s/ρ in `nbins` equal bins of the ring, on a grid of `n` points: the ratio of the
bin integrals of the local superfluid weight and of the bead density of
[`winding_ladder`](@ref); the global fraction is the integral of the weight over N.
"""
function winding_profile(V, L, λ, β, M, N, nbins; n)
    (; Z, weight, density) = winding_ladder(V, L, λ, β, M, N; n)
    return (; fraction = sum(weight[N]) / (N * Z[N + 1]), profile = bin_average(weight[N], nbins) ./ bin_average(density[N], nbins))
end

"""
    grand_canonical_winding_profile(V, L, λ, β, M, μ, capacity, nbins; n) -> (; P, fraction, profile)

The same in the grand-canonical ensemble at chemical potential `μ` restricted to N ≤
`capacity` (docs/derivations.md §12.9): P(m) ∝ e^{βμm} Z_m, the global fraction
Σ_m e^{βμm} ∫weight_m / Σ_m e^{βμm} m Z_m = L²⟨W²⟩/(2λβ⟨N⟩), and the local fraction the ratio
of the bin integrals of Σ_m e^{βμm} weight_m and Σ_m e^{βμm} density_m, with weight_m and
density_m of [`winding_ladder`](@ref), which carry the factor Z_m. The empty system adds
nothing to either.
"""
function grand_canonical_winding_profile(V, L, λ, β, M, μ, capacity, nbins; n)
    (; Z, weight, density) = winding_ladder(V, L, λ, β, M, capacity; n)
    e = [exp(β * μ * m) for m in 1:capacity]
    w, ρ = sum(e .* weight), sum(e .* density)
    return (;
        P = grand_canonical_weights(Z, β, μ),
        fraction = sum(w) / sum(e[m] * m * Z[m + 1] for m in 1:capacity),
        profile = bin_average(w, nbins) ./ bin_average(ρ, nbins),
    )
end
