# Comparison of a sampled distribution with its exact bin probabilities, and the exact
# finite-M distributions of the Gaussian and ideal-boson systems (primitive action).
#
# Samples along one chain are correlated in Monte Carlo time, and the bins of one histogram
# are correlated with each other (they share the normalisation and the configurations). Both
# are handled by independent replicas: every replica is its own chain with its own seed, so
# the replica vectors of bin probabilities are independent draws whose mean is close to
# Gaussian, and Hotelling's T² compares that mean with the exact vector using the sample
# covariance over replicas. No autocorrelation time and no bin independence is assumed.
using LinearAlgebra: Symmetric, cholesky, dot
using SpecialFunctions: beta_inc, erf
include(joinpath(@__DIR__, "references.jl"))

"""
p-value of Hotelling's T² test that the replica vectors (the columns of `x`, one row per
bin) have mean `μ`: with R replicas and K bins, T² (R - K)/(K (R - 1)) follows the F
distribution with (K, R - K) degrees of freedom. Returns `(p, F)`. The bins must not be
linearly dependent, so a normalised histogram leaves at least one bin out.
"""
function hotelling(x::AbstractMatrix, μ::AbstractVector)
    K, R = size(x)
    R > K + 1 || throw(ArgumentError("Hotelling's test needs more replicas ($R) than bins ($K) plus one"))
    m = vec(sum(x; dims = 2)) ./ R
    S = Symmetric((x .- m) * (x .- m)' ./ (R - 1))
    δ = m .- μ
    F = R * dot(δ, cholesky(S) \ δ) * (R - K) / (K * (R - 1))
    # P(F′ > F) for F′ ~ F(K, R - K) is the regularised incomplete beta function at this argument
    return first(beta_inc((R - K) / 2, K / 2, (R - K) / (R - K + K * F))), F
end

"""
Smallest p-value the distribution tests accept. The moment tests of this suite accept four
standard errors, a two-sided probability of 6e-5 for a correct sampler; the distribution
tests use the same false-failure rate.
"""
const P_MIN = 6.0e-5

normal_cdf(x, σ) = (1 + erf(x / (σ * sqrt(2)))) / 2

# Harmonic trap V = ω² x²/2 with mass 1 (λ = 1/2). A permutation cycle of k particles is one
# closed ring of kM beads with time step τ; by translation along the ring every bead has the
# same Gaussian marginal, with the variance of the ring per coordinate.
cycle_variance(k, β, M; ω = 1.0) = mode_x2(periodic(k * M), β / M, ω, k * M, 1.0)

"""
Ideal bosons in the d-dimensional trap of frequency `ω` (mass 1): `(lnZ, fractions)` at
fixed M from the cycle recursion, with `fractions[k]` the fraction of particles in cycles
of length k.
"""
function trapped_boson_cycles(β, M, d, N; ω = 1.0)
    z(k) = exp(d * mode_lnz(periodic(k * M), β / M, ω))
    Z = canonical_partition_functions(z, N)
    return log(Z[N + 1]), [z(k) * Z[N - k + 1] / (N * Z[N + 1]) for k in 1:N]
end

"""
Probability that one coordinate of a bead of `N` ideal bosons in the trap lies in each of
the intervals between consecutive `edges`: a particle is in a cycle of length k with
probability `fractions[k]`, and its beads are then Gaussian with `cycle_variance(k)`.
"""
function trapped_boson_bin_probabilities(edges, β, M, d, N)
    _, fractions = trapped_boson_cycles(β, M, d, N)
    σ = [sqrt(cycle_variance(k, β, M)) for k in 1:N]
    return [sum(fractions[k] * (normal_cdf(b, σ[k]) - normal_cdf(a, σ[k])) for k in 1:N) for (a, b) in zip(edges, edges[2:end])]
end

# Three particles in the trap with pair potential U = κ r²/2 on every pair: a centre of mass
# (ω = 1, periodic) and two relative modes of mass 1 with ω² = 1 + 3κ. A permutation turns
# the relative plane by eigenvalues e^{±iφ}, so its ring closes with the twisted angles
# θₖ = (2πk + φ)/M: φ = 0, 0 for the identity, 0, π for the three exchanges of two particles
# and ±2π/3 for the two cycles of three. The pair distance summed over the three pairs is
# 3 Σ |q|² over the relative modes q, so ⟨r²⟩ per pair is their Σ ⟨|q|²⟩.
twisted(M, φ) = ((2π * k + φ) / M for k in 0:(M - 1))

# The permutation classes of three particles: (number of permutations, twist angles of the two
# relative modes, fractions of the particles in cycles of length 1, 2 and 3).
const THREE_BOSON_CLASSES = (
    (1, (0.0, 0.0), [1.0, 0.0, 0.0]), (3, (0.0, Float64(π)), [1 / 3, 2 / 3, 0.0]), (2, (2π / 3, -2π / 3), [0.0, 0.0, 1.0]),
)

"""ln z of the two relative modes of three particles in `d` dimensions, for each class of `THREE_BOSON_CLASSES`."""
three_boson_lnz(β, M, d; κ) = [d * sum(mode_lnz(twisted(M, φ), β / M, sqrt(1 + 3κ)) for φ in φs) for (_, φs, _) in THREE_BOSON_CLASSES]

"""Probability of each class of `THREE_BOSON_CLASSES` for three bosons."""
function three_boson_weights(β, M, d; κ)
    lnz = three_boson_lnz(β, M, d; κ)
    w = [n * exp(l - maximum(lnz)) for ((n, _, _), l) in zip(THREE_BOSON_CLASSES, lnz)]
    return w ./ sum(w)
end


"""
Gaussian mixture of the displacement x_p - x_q between two of n = 2 or 3 bosons at one time
slice in the one-dimensional trap with pair potential κ r²/2 (mass 1): a vector of
`(weight, variance)` pairs, averaged over the pairs and the permutations. For n = 2 the
relative coordinate (mass 1/2) is periodic for the identity and antiperiodic for the
exchange. For n = 3 the orthonormal Jacobi modes q₁ = (x₁ - x₂)/√2, q₂ (mass 1,
ω² = 1 + 3κ) are periodic for the identity, turn by ±2π/3 for the cycles of three, and for
a transposition are antiperiodic along the exchanged pair's direction and periodic across
it; a pair is that pair with probability 1/3 and at 60° to it otherwise. Each class is
weighted by `three_boson_weights`.
"""
function trapped_pair_mixture(β, M, n; κ)
    τ = β / M
    if n == 2
        p, ω = exchange_probability(β, M, 1, κ), relative_ω(κ)
        return [(1 - p, mode_x2(periodic(M), τ, ω, M, 0.5)), (p, mode_x2(antiperiodic(M), τ, ω, M, 0.5))]
    end
    n == 3 || throw(ArgumentError("n must be 2 or 3"))
    v(φ) = mode_x2(twisted(M, φ), τ, sqrt(1 + 3κ), M, 1.0)
    w = three_boson_weights(β, M, 1; κ)    # the classes of `THREE_BOSON_CLASSES`
    return [
        (w[1], 2v(0.0)),
        (w[2] / 3, 2v(π)), (2w[2] / 3, (v(π) + 3v(0.0)) / 2),
        (w[3], 2v(2π / 3)),
    ]
end

"""Probability that |x| < a for the Gaussian mixture `mixture` of `(weight, variance)` pairs."""
mixture_below(mixture, a) = sum(w * erf(a / sqrt(2σ²)) for (w, σ²) in mixture)

# One coordinate of the one-body density matrix of a free particle on the ring of length L at
# inverse temperature kβ, without the factor 1/L: Σ_q exp(-kβλq²) cos(qx), q = 2πm/L. At
# x = 0 it is the cycle partition function per dimension.
ring_kernel(x, k, β, L, λ; mmax = 40) = sum(exp(-k * β * λ * (2π * m / L)^2) * cos(2π * m * x / L) for m in (-mmax):mmax)

"""
Probability density on the torus of the displacement Δ between two of `N` ideal bosons at
equal imaginary time, in d = length(Δ) dimensions. The two beads lie on different cycles
(lengths k₁, k₂; uniform in Δ) or on one cycle of length k₁ + k₂, k₁ particle periods
apart, which gives the exchange term ρ(Δ; k₁β) ρ(Δ; k₂β):

p(Δ) = Σ_{k₁,k₂ ≥ 1, k₁+k₂ ≤ N} [z(k₁) z(k₂) + ρ(Δ; k₁β) ρ(Δ; k₂β)] Z_{N-k₁-k₂} / (N (N-1) Z_N L^d),

with ρ(Δ; kβ) = Π_i ring_kernel(Δ_i, k) and z(k) = ρ(0; kβ). It integrates to one because
Σ [z(k₁) z(k₂) + z(k₁+k₂)] Z_{N-k₁-k₂} = N (N-1) Z_N. Free links are exact at any M.
"""
function free_boson_pair_density(Δ, β, L, λ, N)
    d = length(Δ)
    ρ(x, k) = prod(ring_kernel(xi, k, β, L, λ) for xi in x)
    z(k) = ring_kernel(0.0, k, β, L, λ)^d
    Z = canonical_partition_functions(z, N)
    total = sum((z(k1) * z(k2) + ρ(Δ, k1) * ρ(Δ, k2)) * Z[N - k1 - k2 + 1] for k1 in 1:(N - 1) for k2 in 1:(N - k1))
    return total / (N * (N - 1) * Z[N + 1] * L^d)
end

"""
Integral of the two-dimensional density `p(Δ)` over the annulus a < |Δ| < b: the trapezoid
rule in the angle, which converges spectrally for a periodic integrand, and Simpson's rule
in the radius.
"""
function annulus_integral(p, a, b; nr = 24, nφ = 48)
    h = (b - a) / nr
    ring(r) = r * (2π / nφ) * sum(p((r * cos(φ), r * sin(φ))) for φ in range(0; step = 2π / nφ, length = nφ))
    return h / 3 * sum((i == 0 || i == nr ? 1 : isodd(i) ? 4 : 2) * ring(a + i * h) for i in 0:nr)
end

"""
Area of the part of the disc |Δ| < r inside the square box of side L centred on the origin,
the measure of the minimum-image distance of a uniformly distributed pair in two
dimensions: the whole disc up to r = L/2, the disc less four circular segments up to the
corner at L/√2, and the box beyond.
"""
function disc_in_box(r, L)
    h = L / 2
    r <= h && return π * r^2
    r >= h * sqrt(2) && return L^2
    return π * r^2 - 4 * (r^2 * acos(h / r) - h * sqrt(r^2 - h^2))
end
