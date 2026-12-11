# Exact zero-mode distributions of hard points on a ring in the grand-canonical ensemble, and a
# maximum-likelihood discrete Gaussian by moment matching, neither of which uses the
# package's fit.

"""
    hard_point_zero_modes(β, L, μ; capacity, wmax, λ = 0.5) -> (; N, PN, W, PW)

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
    PW = [sum(Ξ[i] * cos(θs[i] * W) for i in 1:grid) for W in (-wmax):wmax]
    return (; N = 0:capacity, PN = weights ./ sum(weights), W = (-wmax):wmax, PW = PW ./ sum(PW))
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
