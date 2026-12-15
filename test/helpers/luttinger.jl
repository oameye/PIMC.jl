# Exact zero-mode distributions of hard points on a ring in the grand-canonical ensemble, a
# maximum-likelihood discrete Gaussian by moment matching, and the Bethe-ansatz Luttinger
# parameter K(γ) of the Lieb-Liniger gas by Nyström discretisation, none of which uses the
# package's fit.
using LinearAlgebra: I, SymTridiagonal, dot, eigen, lu

"""
    hard_point_zero_modes(β, L, μ; capacity, wmax, λ = 0.5) -> (; N, pN, W, pW)

Exact continuum distributions of the particle number N = 0..`capacity` and of the winding
number W = -`wmax`..`wmax` of hard points (the Tonks gas) on a ring of length `L`, in the
grand-canonical ensemble at chemical potential `μ`. The winding is conditioned on |W| ≤
`wmax`, as `distribution` does. Hard points are free fermions, and the boson twist
e^{iθ} of the boundary condition becomes the twist θ + π (N - 1) of the fermion momenta
k = (2πI + θ + π (N - 1))/L. With Z_N(θ) the N-particle partition function of those
fermions, the grand partition function Ξ(θ) = Σ_N e^{βμN} Z_N(θ) is the Fourier series
Σ_W P(W) e^{iθW}, which a sum over a regular grid of θ inverts exactly for |W| below the grid
size. P(N) is the term of the θ = 0 sum.
"""
function hard_point_zero_modes(β, L, μ; capacity, wmax, λ = 0.5)
    grid, window = 4 * (wmax + 1), 40
    θs = 2π .* (0:(grid - 1)) ./ grid
    weights = zeros(capacity + 1)            # e^{βμN} Z_N(0)
    Ξ = zeros(grid)
    for (i, θ) in enumerate(θs), N in 0:capacity
        e = zeros(N + 1)                     # elementary symmetric polynomials of the fermion weights
        e[1] = 1.0
        for I in (-window):window
            x = exp(-β * λ * ((2π * I + θ + π * (N - 1)) / L)^2)
            for m in N:-1:1
                e[m + 1] += x * e[m]
            end
        end
        Ξ[i] += exp(β * μ * N) * e[N + 1]
        i == 1 && (weights[N + 1] = exp(β * μ * N) * e[N + 1])
    end
    pW = [sum(Ξ[i] * cos(θs[i] * W) for i in 1:grid) for W in (-wmax):wmax]
    return (; N = 0:capacity, pN = weights ./ sum(weights), W = (-wmax):wmax, pW = pW ./ sum(pW))
end

"""
    discrete_gaussian_fit(axis, p; shifted) -> (; a, ν)

Maximum-likelihood fit of P(n) ∝ e^{-a(n - ν)²} on the integers `axis`, normalised over `axis`
alone, to the probabilities `p`. The maximum matches the model's moments to the data's: ⟨n⟩ and
Var(n) with `shifted`, ⟨n²⟩ at ν = 0 without. Nested bisection, a on the outside.
"""
function discrete_gaussian_fit(axis, p; shifted)
    moments(a, ν) = (w = exp.(-a .* (axis .- ν) .^ 2); w ./= sum(w); (sum(w .* axis), sum(w .* axis .^ 2)))
    bisect(f, lo, hi) = (
        for _ in 1:200
            mid = (lo + hi) / 2
            f(mid) > 0 ? (hi = mid) : (lo = mid)
        end; (lo + hi) / 2
    )
    q = p ./ sum(p)
    m1, m2 = sum(q .* axis), sum(q .* axis .^ 2)
    shifted || return (; a = bisect(a -> m2 - moments(a, 0.0)[2], 1.0e-6, 100.0), ν = 0.0)
    centre(a) = bisect(ν -> moments(a, ν)[1] - m1, first(axis) - 1.0, last(axis) + 1.0)
    variance(a) = (ν = centre(a); (_, second) = moments(a, ν); second - m1^2)
    a = bisect(a -> (m2 - m1^2) - variance(a), 1.0e-6, 100.0)
    return (; a, ν = centre(a))
end

# Nodes and weights of the n-point Gauss-Legendre rule on [-1, 1] from the Golub-Welsch
# tridiagonal matrix.
function gauss_legendre_rule(n::Int)
    off = [k / sqrt(4 * k^2 - 1) for k in 1:(n - 1)]
    F = eigen(SymTridiagonal(zeros(n), off))
    return F.values, 2 .* (F.vectors[1, :] .^ 2)
end

# Solve the Lieb-Liniger Fredholm integral equations at dimensionless parameter λ_ll = c / Q
# by Nyström discretisation on the n-point Gauss-Legendre rule.
function lieb_liniger_at_lambda(λ_ll::Float64, x::Vector{Float64}, w::Vector{Float64})
    n = length(x)
    A = Matrix{Float64}(I, n, n)
    for j in 1:n, i in 1:n
        A[i, j] -= (λ_ll / π) * w[j] / (λ_ll^2 + (x[i] - x[j])^2)
    end
    F = lu(A)
    g = F \ fill(1 / (2π), n)
    Z = F \ ones(n)
    γ = λ_ll / dot(w, g)
    e = (γ / λ_ll)^3 * dot(w, (x .^ 2) .* g)
    # Evaluate Z(1) from the integral equation directly rather than extrapolating the nodes.
    Z1 = 1.0 + (λ_ll / π) * sum(w[j] * Z[j] / (λ_ll^2 + (1.0 - x[j])^2) for j in 1:n)
    return (; γ, e, K = Z1^2)
end

"""
    lieb_liniger_bethe(γ; n = 64) -> (; γ, e, K, μ)

Ground-state dimensionless energy `e(γ)` (so E/N = λρ² e(γ)), Luttinger parameter `K(γ)`,
and dimensionless chemical potential `μ = 3e - γ e'(γ)` (so the physical chemical potential
is λρ² μ) of the one-dimensional Lieb-Liniger gas at dimensionless coupling γ = c/ρ =
g/(2λρ), from the Bethe-ansatz integral equations solved by Nyström discretisation on `n`
Gauss-Legendre nodes. `K(γ) = Z(1)²` comes from the dressed charge Z(x) at the Fermi
rapidity and agrees with the sound-velocity form π/√(3e - 2γ e' + ½ γ² e'') to 10⁻⁸.
"""
function lieb_liniger_bethe(γ_target::Real; n::Int = 64)
    γt = Float64(γ_target)
    0 < γt < Inf || throw(ArgumentError("γ must be positive and finite, got $γt"))
    x, w = gauss_legendre_rule(n)
    lo, hi = min(1.0e-6, γt / 100), max(10.0, 2γt)
    while lieb_liniger_at_lambda(lo, x, w).γ > γt
        lo /= 2
    end
    while lieb_liniger_at_lambda(hi, x, w).γ < γt
        hi *= 2
    end
    for _ in 1:100
        mid = sqrt(lo * hi)
        if lieb_liniger_at_lambda(mid, x, w).γ < γt
            lo = mid
        else
            hi = mid
        end
    end
    λ_ll = sqrt(lo * hi)
    res = lieb_liniger_at_lambda(λ_ll, x, w)
    δ = 1.0e-4 * λ_ll
    rm = lieb_liniger_at_lambda(λ_ll - δ, x, w)
    rp = lieb_liniger_at_lambda(λ_ll + δ, x, w)
    ep = (rp.e - rm.e) / (rp.γ - rm.γ)
    return (; res.γ, res.e, res.K, μ = 3 * res.e - res.γ * ep)
end
