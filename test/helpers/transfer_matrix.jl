# Exact finite-M references on the torus by the transfer matrix on a grid, for one particle
# in any potential with either action, and for two particles on a ring.
#
# The sampled weight of one closed path is Π_j ρ_T(x_j, x_{j+1}; τ) exp(-τ W_τ(x_j)) with ρ_T
# the free propagator on the torus, the Gaussian summed over the periodic images of the
# link (docs/derivations.md §1), and W_τ the potential term of the action: V for `Primitive`,
# V + (τ²λ/12)|∇V|² for `TakahashiImada` (§17). Hence
#
#     Z_M = Tr T^M,   T(x, y) = e^{-τW_τ(x)/2} ρ_T(x, y; τ) e^{-τW_τ(y)/2}.
#
# On a regular grid of n points per coordinate the integrals over the beads become sums. The
# integrand is smooth and periodic, so the sums converge faster than any power of the spacing
# h once h is below the width √(2λτ) of a link.
#
# The energy is the one `ThermodynamicEnergy` measures, -∂ ln Z/∂β at fixed M:
#
#     E = -(1/M) ∂_τ ln Z_M = -Tr(T^{M-1} ∂_τT)/Tr T^M,
#     ∂_τT = -(E T + T E)/2 + e^{-τW/2} (∂_τρ_T) e^{-τW/2},   E = ∂(τW_τ)/∂τ on the diagonal,
#     ∂_τρ_T(Δ) = Σₙ ρ₀(Δ + nL) (-1/2τ + (Δ + nL)²/4λτ²) per coordinate,
#
# with ∂(τW_τ)/∂τ = V for the primitive action and V + (τ²λ/4)|∇V|² for Takahashi-Imada. The
# kinetic term of a link is its squared length averaged over the images, as in the estimator,
# so the sum is exact for a coarse link as well: the free particle then has the energy of the
# momentum sum for every M, which a nearest-image link would miss.
#
# The bead density is n(x) = T^M(x, x)/Z_M. T, ∂_τT and T^{M-1} are symmetric, so each trace
# is a Frobenius product and each diagonal element of T^M a column product.
#
# A closed path of k particles in one permutation cycle is a ring of kM beads with the same
# time step, so ideal bosons follow from z_k = Tr T^{kM} and its energy, k times the energy of
# `transfer_matrix` at kM beads (`ideal_bosons` in references.jl).
#
# The coordinates need not be those of one particle: two particles on a ring are one point
# (x₁, x₂) of a two-dimensional torus whose potential is V(x₁) + V(x₂) + U(x₁ - x₂), since
# the primitive pair action is -τ U per slice (`pair_on_ring`).
#
# The functions here use `grand_canonical_weights` and `canonical_partition_functions` of
# references.jl, which the including file loads.
using PathIntegralMonteCarlo: Primitive, TakahashiImada, potential, potential_and_gradient!
using LinearAlgebra: Diagonal, I, Symmetric, dot, eigen, kron, mul!, transpose!, tr

"""Cell-centred grid of `n` points on [-L/2, L/2)."""
grid_axis(L, n) = range(-L / 2 + L / 2n; step = L / n, length = n)

"""
    link_sum(f, L, λ, τ, n) -> Matrix

One coordinate of the link on the grid of `n` points: entry (i, j) is the sum over the
periodic images of ρ₀(X; τ) f(X) times the grid spacing, with X = x_j - x_i + image·L the
displacement of the link from x_i to x_j. Images beyond `reach` have a weight below the
smallest Float64.
"""
function link_sum(f, L, λ, τ, n)
    x = grid_axis(L, n)
    reach = ceil(Int, 0.5 + sqrt(2800 * λ * τ) / L)
    K = zeros(n, n)
    for j in 1:n, i in 1:n, image in (-reach):reach
        X = x[j] - x[i] + image * L
        K[i, j] += exp(-X^2 / (4λ * τ)) / sqrt(4π * λ * τ) * step(x) * f(X)
    end
    return K
end

# ρ_T times the grid spacing, and its τ derivative.
link_matrices(L, λ, τ, n) = (link_sum(X -> 1.0, L, λ, τ, n), link_sum(X -> -1 / 2τ + X^2 / (4λ * τ^2), L, λ, τ, n))

"""
    transfer_power(T, k, d, p) -> T^p

The power `p ≥ 1` of the transfer matrix `T` = Diagonal(d) K Diagonal(d), with K = k for one
coordinate and K = kron(k, k) for two, where `k` is the symmetric link of one coordinate.
For two coordinates on n points each, T is n² × n², and a dense product costs O(n⁶); T^p is
built instead by p - 1 products with T, each applying k to one coordinate at a time, O(n⁵).
T^p is symmetric, so a product may return its transpose.
"""
function transfer_power(T, k, d, p)
    p >= 1 || throw(ArgumentError("p must be at least 1"))
    n = size(k, 1)
    size(T, 1) == n && return T^p              # one coordinate: small and dense
    P, Y = copy(T), similar(T)
    for _ in 2:p
        Y .= d .* P
        mul!(reshape(P, n, :), k, reshape(Y, n, :))     # (1 ⊗ k) D P on the first coordinate
        transpose!(Y, P)
        mul!(reshape(P, :, n), reshape(Y, :, n), k)     # transposed, (k ⊗ 1) on the second
        P .*= d'                                        # (D K D P)ᵀ = (T P)ᵀ
    end
    return P
end

# The potential `V`, a package potential or a function of the coordinate vector, at x.
potential_at(V::PathIntegralMonteCarlo.AbstractPotential, x) = potential(V, x)
potential_at(V, x) = V(x)

# W_τ(x) and ∂(τW_τ)/∂τ at one point. Takahashi-Imada needs the gradient of a package potential.
bead_terms(::Primitive, V, x, τ, λ) = (v = potential_at(V, x); (v, v))
function bead_terms(::TakahashiImada, V::PathIntegralMonteCarlo.AbstractPotential, x, τ, λ)
    g = zeros(length(x))
    v = potential_and_gradient!(g, V, x)
    G = sum(abs2, g)
    return v + τ^2 * λ / 12 * G, v + τ^2 * λ / 4 * G
end

# The grid axis, T, ∂_τT, T^{M-1} and the link of one coordinate, in `dim` ∈ (1, 2)
# coordinates, for the bead terms `terms(x) = (W_τ(x), ∂(τW_τ)/∂τ)`.
function transfer_operators(terms, L, λ, τ, M; n, dim)
    x = grid_axis(L, n)
    k, dk = link_matrices(L, λ, τ, n)
    if dim == 1
        K, dK = k, dk
        points = [[a] for a in x]
    elseif dim == 2
        # column-major: the first coordinate runs fastest, as in `kron(second, first)`
        K, dK = kron(k, k), kron(dk, k) + kron(k, dk)
        points = [[a, b] for b in x for a in x]
    else
        throw(ArgumentError("dim must be 1 or 2"))
    end
    bead = map(terms, points)
    w, e = first.(bead), last.(bead)
    d = exp.(-τ / 2 .* w)
    T = d .* K .* d'
    dT = d .* dK .* d' .- (e .* T .+ T .* e') ./ 2
    return x, T, dT, transfer_power(T, k, d, M - 1)
end

"""
    transfer_matrix(V, L, λ, τ, M; n, dim, action = Primitive()) -> (; lnz, energy, axis, density)

ln Z_M, the exact energy and the bead density of one closed path of `M` beads on the torus of
side `L` in `dim` ∈ (1, 2) coordinates, for the potential `V` (a package potential, or a
function of the coordinate vector for the primitive action) and the action `action` with
time step `τ`. `density` integrates to one and is indexed `density[i₁, i₂]` on `axis`; `n`
is the number of grid points per coordinate.
"""
function transfer_matrix(V, L, λ, τ, M; n, dim, action = Primitive())
    x, T, dT, P = transfer_operators(p -> bead_terms(action, V, p, τ, λ), L, λ, τ, M; n, dim)
    Z = dot(P, T)
    density = [dot(view(P, :, i), view(T, :, i)) for i in axes(T, 2)] ./ (Z * step(x)^dim)
    return (; lnz = log(Z), energy = -dot(P, dT) / Z, axis = x, density = dim == 1 ? density : reshape(density, n, n))
end

"""Minimum-image representative of a coordinate difference on a ring of length `L`."""
ring_separation(r, L) = r - L * round(r / L)

"""
    pair_on_ring(V, U, L, λ, τ, M; n, bosons) -> (; energy, r2, exchange)

Two particles on a ring of length `L`, each in the potential `V(x)` of its wrapped
coordinate, with the pair potential `U(r)` of their minimum-image separation in the
primitive action: exact energy, mean square separation per slice and probability of the
exchanged permutation. The pair is one point (x₁, x₂) of a two-dimensional torus with the
potential V(x₁) + V(x₂) + U(x₁ - x₂). For bosons the path may also close onto the swapped
point, which adds Tr(S T^M) with S the exchange of the two coordinates; S commutes with T
because that potential is symmetric. U of the minimum image has a cusp at r = L/2, through
which the grid sums converge as h² only; the result is extrapolated in h² from grids of `n`
and `3n/2` points per coordinate (for κr²/2 on L = 2 at τ = 1/4, n = 32 is then within 1e-7).
"""
function pair_on_ring(V, U, L, λ, τ, M; n, bosons::Bool)
    iseven(n) || throw(ArgumentError("n must be even"))
    coarse, fine = pair_on_grid(V, U, L, λ, τ, M, n, bosons), pair_on_grid(V, U, L, λ, τ, M, 3n ÷ 2, bosons)
    return map((a, b) -> (9b - 4a) / 5, coarse, fine)
end

function pair_on_grid(V, U, L, λ, τ, M, n, bosons)
    potential(p) = V(p[1]) + V(p[2]) + U(ring_separation(p[1] - p[2], L))
    x, T, dT, P = transfer_operators(p -> (v = potential(p); (v, v)), L, λ, τ, M; n, dim = 2)
    rr = [ring_separation(a - b, L)^2 for b in x for a in x]
    swap = vec(permutedims(reshape(1:(n^2), n, n)))          # index of (x₂, x₁)
    S = bosons ? view(P, swap, :) : zero(P)                  # S T^{M-1}
    Z1, ZS = dot(P, T), dot(S, T)
    weight = vec(sum(P .* T; dims = 2)) .+ vec(sum(S .* T; dims = 2))
    return (; energy = -(dot(P, dT) + dot(S, dT)) / (Z1 + ZS), r2 = dot(weight, rr) / (Z1 + ZS), exchange = ZS / (Z1 + ZS))
end

"""
    pair_winding_on_ring(V, U, L, λ, τ, M, n)

Exact finite-M mean square total winding of two distinguishable particles on a ring, from the second
derivative of the twisted transfer matrix. The link twist weights each image by
`exp(iθX/L)`, where `X` is its displacement, so the second derivative gives the squared
sum of the two particles' winding numbers. The grid quadrature is extrapolated from `n`
and `3n/2` points per coordinate.
"""
function pair_winding_on_ring(V, U, L, λ, τ, M, n)
    coarse = pair_winding_grid(V, U, L, λ, τ, M, n)
    fine = pair_winding_grid(V, U, L, λ, τ, M, 3n ÷ 2)
    return (9fine - 4coarse) / 5
end

function pair_winding_grid(V, U, L, λ, τ, M, n)
    x = grid_axis(L, n)
    K0, K1, K2 = (link_sum(f, L, λ, τ, n) for f in (X -> 1.0, X -> X, X -> X^2))
    q = n^2
    d = [exp(-τ / 2 * (V(a) + V(b) + U(ring_separation(a - b, L)))) for b in x for a in x]
    T = d .* kron(K0, K0) .* d'
    B = d .* (kron(K1, K0) + kron(K0, K1)) .* d' ./ L
    C = d .* (kron(K2, K0) + 2 * kron(K1, K1) + kron(K0, K2)) .* d' ./ L^2
    P, P1, P2 = Matrix{Float64}(I, q, q), zeros(q, q), zeros(q, q)
    for _ in 1:M
        P2, P1, P = P2 * T + 2 * P1 * B + P * C, P1 * T + P * B, P * T
    end
    return tr(P2) / tr(P)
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
    winding_ladder(V, L, λ, β, M, N; n, action = Primitive()) -> (; Z, weight, density)

Canonical partition functions `Z[m + 1]` of m = 0..`N` ideal bosons on a ring of length `L`
in the potential `V(x)` of their coordinate, at `M` beads with the given action, and for
each m = 1..N on a grid of `n` points the local superfluid weight `weight[m]` and the bead
density of one slice `density[m]`, both multiplied by Z_m (docs/derivations.md §14). With X
the displacement of a link, summed over its periodic images, the twisted links

    T₁(x, y) = e^{-τWτ(x)/2} Σₙ X ρ₀(X) e^{-τWτ(y)/2},   T₂ the same with X²,   X = y - x + nL,

give for one cycle of k particles, a ring of kM links, the correlation of its winding with a
link leaving the bead at x,

    G_k(x) = [T₁ Σ_{a=0}^{kM-2} T^a T₁ T^{kM-2-a} + T₂ T^{kM-1}](x, x) :

the first term pairs the link with each other link of the cycle, the second with itself. A
link of one cycle does not correlate with the winding of another, whose mean is zero by path
reversal. In the canonical cycle expansion, Z_m = (1/m) Σ_k Tr(T^{kM}) Z_{m-k}, so
Z_m times the local superfluid weight is (M/2λβ) Σ_k Z_{m-k} G_k(x) and Z_m times the bead
density is Σ_k Z_{m-k} T^{kM}(x, x). Each is a density per grid point: its sum over the grid
is its integral over the ring. For `TakahashiImada`, the transfer matrix uses the effective
potential and the profile is binned at the shifted bead positions.
"""
function winding_ladder(V, L, λ, β, M, N; n, action = Primitive())
    τ = β / M
    x = grid_axis(L, n)
    K0, K1, K2 = (link_sum(f, L, λ, τ, n) for f in (X -> 1.0, X -> X, X -> X^2))
    # a package potential reads a vector, a function of the coordinate a number
    W = [first(bead_terms(action, V, V isa PathIntegralMonteCarlo.AbstractPotential ? [y] : y, τ, λ)) for y in x]
    D = Diagonal(exp.(-τ / 2 .* W))
    T, T1, T2 = D * K0 * D, D * K1 * D, D * K2 * D
    P = [T^a for a in 0:(N * M)]                           # P[a + 1] = T^a
    Z = canonical_partition_functions(k -> sum(P[k * M + 1][i, i] for i in 1:n), N)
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
    winding_profile(V, L, λ, β, M, N, nbins; n, action = Primitive()) -> (; fraction, profile)

Exact winding superfluid fraction of `N` ideal bosons on a ring of length `L` in the
potential `V(x)` of their coordinate, at `M` beads with the given action, and its local
fraction ρ_s/ρ in `nbins` equal bins of the ring, on a grid of `n` points: the ratio of the
bin integrals of the local superfluid weight and of the bead density of
[`winding_ladder`](@ref); the global fraction is the integral of the weight over N.
"""
# The coordinate at which `Density` bins a bead at x under the Takahashi-Imada action.
function shifted_coordinate(V::PathIntegralMonteCarlo.AbstractPotential, x, τ, λ, L)
    gradient = zeros(1)
    potential_and_gradient!(gradient, V, [x])
    return mod(x + τ^2 * λ / 6 * gradient[1] + L / 2, L) - L / 2
end

function winding_profile(V, L, λ, β, M, N, nbins; n, action = Primitive())
    (; Z, weight, density) = winding_ladder(V, L, λ, β, M, N; n, action)
    profile = if action isa Primitive
        bin_average(weight[N], nbins) ./ bin_average(density[N], nbins)
    else
        x = grid_axis(L, n)
        Δ = L / nbins
        weight_bins, density_bins = zeros(nbins), zeros(nbins)
        for i in eachindex(x)
            coordinate = shifted_coordinate(V, x[i], β / M, λ, L)
            bin = clamp(floor(Int, (coordinate + L / 2) / Δ) + 1, 1, nbins)
            weight_bins[bin] += weight[N][i]
            density_bins[bin] += density[N][i]
        end
        weight_bins ./ density_bins
    end
    return (; fraction = sum(weight[N]) / (N * Z[N + 1]), profile)
end

"""
    band_effective_mass_ratio(V, L, λ, τ; n)

The zero-temperature ratio `m/m*` from the curvature of the largest eigenvalue of the
one-step transfer matrix under a twist across one period of length `L`. The twist
derivatives use the first and second link-displacement moments.
"""
function band_effective_mass_ratio(V, L, λ, τ; n)
    x = grid_axis(L, n)
    K0, K1, K2 = (link_sum(f, L, λ, τ, n) for f in (X -> 1.0, X -> X, X -> X^2))
    d = exp.(-τ / 2 .* [potential_at(V, [a]) for a in x])
    T = d .* K0 .* d'
    B = d .* K1 .* d' ./ L
    C = d .* K2 .* d' ./ L^2
    eigenvalues, vectors = eigen(Symmetric(T))
    λ0, v = eigenvalues[end], vectors[:, end]
    # Second-order eigenvalue perturbation for T'(0) = iB and T''(0) = -C.
    curvature = -dot(v, C * v) + 2sum(abs2(dot(vectors[:, j], B * v)) / (λ0 - eigenvalues[j]) for j in 1:(n - 1))
    # E''(0) = -curvature/(τλ0), and the crystal momentum is θ/L.
    return -L^2 * curvature / (2λ * τ * λ0)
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
