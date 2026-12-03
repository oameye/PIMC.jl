# Exact finite-M reference for one particle in any potential on the torus, for either action,
# by the transfer matrix on a grid.
#
# The sampled weight of one closed path is Π_j ρ_T(x_j, x_{j+1}; τ) exp(-τ W_τ(x_j)) with ρ_T
# the free propagator on the torus (the Gaussian summed over the periodic images of the link)
# and W_τ the potential term of the action: V for `Primitive`, V + (τ²λ/12)|∇V|² for
# `TakahashiImada` (docs/derivations.md §17). Hence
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
# with ∂(τW_τ)/∂τ = V for the primitive action and V + (τ²λ/4)|∇V|² for Takahashi-Imada.
# The bead density is n(x) = T^M(x, x)/Z_M. T and ∂_τT are symmetric, so each trace is an
# element-wise sum.
#
# A closed path of k particles in one permutation cycle is a ring of kM beads with the same
# time step, so ideal bosons follow from z_k = Tr T^{kM} and its energy, k times the energy of
# `action_transfer_matrix` at kM beads (`ideal_bosons` in references.jl).
using PIMC: Primitive, TakahashiImada, potential, potential_and_gradient!

"""Cell-centred grid of `n` points on [-L/2, L/2)."""
grid_axis(L, n) = range(-L / 2 + L / 2n; step = L / n, length = n)

# W_τ(x) and ∂(τW_τ)/∂τ at one point.
bead_terms(::Primitive, V, x, τ, λ) = (v = potential(V, x); (v, v))
function bead_terms(::TakahashiImada, V, x, τ, λ)
    g = zeros(length(x))
    v = potential_and_gradient!(g, V, x)
    G = sum(abs2, g)
    return v + τ^2 * λ / 12 * G, v + τ^2 * λ / 4 * G
end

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
    action_transfer_matrix(V, action, L, λ, τ, M; n, dim) -> (; lnz, energy, axis, density)

ln Z_M, the exact energy and the bead density of one particle of `M` beads on the torus of side `L` in
`dim` ∈ (1, 2) dimensions, for the potential `V` and the action `action` with time step `τ`.
`density` integrates to one and is indexed `density[i₁, i₂]` on `axis`; `n` is the number of
grid points per coordinate.
"""
function action_transfer_matrix(V, action, L, λ, τ, M; n, dim)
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
    terms = [bead_terms(action, V, p, τ, λ) for p in points]
    w, e = first.(terms), last.(terms)
    d = exp.(-τ / 2 .* w)
    T = d .* K .* d'
    dT = d .* dK .* d' .- (e .* T .+ T .* e') ./ 2
    P = T^(M - 1)
    Z = sum(P .* T)
    density = vec(sum(P .* T; dims = 2)) ./ (Z * step(x)^dim)
    return (; lnz = log(Z), energy = -sum(P .* dT) / Z, axis = x, density = dim == 1 ? density : reshape(density, n, n))
end
