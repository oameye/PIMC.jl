# The grid, the link and the powers of the transfer matrix shared by the transfer-matrix
# references on the torus (transfer_matrix.jl, action_transfer_matrix.jl, ring_transfer.jl).
using LinearAlgebra: mul!, transpose!

"""Cell-centred grid of `n` points on [-L/2, L/2)."""
grid_axis(L, n) = range(-L / 2 + L / 2n; step = L / n, length = n)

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
