"""
    InverseSquareInteraction(g)

Repulsive inverse-square pair potential V(r) = g/r², g > 0, in one, two or three
dimensions, with the exact two-body propagator as pair action (`docs/derivations.md` §19).
`g` is an energy times a length squared, in the units of the kinetic term λ∇²; the
dimensionless coupling is γ = g/(2λ), which is g m/ħ² for λ = ħ²/(2m). In one dimension it
is the Calogero interaction with g = 2λ α(α - 1), α > 1: two particles in a trap of
frequency ω have the relative levels ω(2n + α + 1/2), those of two free fermions (α = 1)
shifted by ω(α - 1). A [`System`](@ref) prepares it for its dimension
([`InverseSquarePropagator`](@ref PathIntegralMonteCarlo.InverseSquarePropagator)).

With σ = 2λτ, z = |r||r′|/(2σ) and c = r̂·r̂′ for a link of the relative coordinate from r
to r′, each partial wave ℓ of the relative propagator is the free one with its Bessel order
ℓ + (d - 2)/2 raised to νℓ = √((ℓ + (d - 2)/2)² + γ). With Ĩ_ν(z) = e⁻ᶻ I_ν(z) and the
Chebyshev and Legendre polynomials T_m and P_ℓ:

- d = 1: ρ/ρ₀ = √(2πz) Ĩ_ν(z), ν = √(1/4 + γ), for a link on one side of contact, and 0
  for a link that crosses it: the even and odd waves share the order ν, so worldlines
  cannot cross, as for a hard core;
- d = 2: ρ/ρ₀ = e^{z(1 - c)} [Ĩ_{ν₀}(z) + 2 Σ_{m ≥ 1} T_m(c) Ĩ_{ν_m}(z)];
- d = 3: ρ/ρ₀ = √(π/(2z)) e^{z(1 - c)} Σ_ℓ (2ℓ + 1) P_ℓ(c) Ĩ_{ν_ℓ}(z).

The sums run until the remaining partial waves are below 10⁻¹⁷ of the summed magnitudes,
about 9√z terms for large z, or until they underflow. Ĩ_ν is computed from Base alone, to
5·10⁻¹⁵ of the scale 1/√(2πz) of Ĩ₀ ([`scaled_besseli`](@ref PathIntegralMonteCarlo.scaled_besseli)). The
propagator vanishes at contact in every dimension, so the pair action is `-Inf` there.

Where c < 0 the sums alternate and lose relative accuracy as e^{z(1 - c)}, which never
exceeds exp(|r - r′|²/(4σ)): the propagator is off by at most about 10⁻¹⁵ of the free peak
(4πσ)^{-d/2} on any link. The repulsion holds ρ/ρ₀ in [0, 1], and the evaluated ratio is
kept there; the τ-derivative is that of the action so evaluated.

In a periodic box a pair link is read against the nearest image of contact
([`link_geometry`](@ref PathIntegralMonteCarlo.link_geometry)), and the other images of the 1/r² tail are not
summed: the interaction is g/r² of the minimum-image separation, not its periodic sum (in
one dimension that sum is the Sutherland potential). [`System`](@ref) requires L ≥ 8√σ of
a pair propagator. The interaction has no finite range, so pairs are not pruned. Its pair
virial U + r·∇U/2 vanishes for g/r², so [`VirialEnergy`](@ref) is available. The cost of a pair
link in two and three dimensions grows as √z for large z.
"""
struct InverseSquareInteraction <: AbstractInteraction
    g::Float64
    function InverseSquareInteraction(g::Real)
        0 < g < Inf || throw(ArgumentError("g must be positive and finite, got $g"))
        return new(Float64(g))
    end
end

"""
    InverseSquarePropagator

The exact pair propagator of an [`InverseSquareInteraction`](@ref) in `dim` = 1, 2 or 3
dimensions, built by [`prepare_interaction`](@ref PathIntegralMonteCarlo.prepare_interaction). The time step
and λ enter through the arguments of the pair action, so one prepared value serves every
system of its dimension.
"""
struct InverseSquarePropagator <: AbstractInteraction
    g::Float64
    dim::Int
    function InverseSquarePropagator(g::Float64, dim::Int)
        0 < g < Inf || throw(ArgumentError("g must be positive and finite, got $g"))
        1 <= dim <= 3 || throw(ArgumentError("InverseSquareInteraction needs dim = 1, 2 or 3, got $dim"))
        return new(g, dim)
    end
end

function prepare_interaction(U::InverseSquareInteraction, dim::Int, τ::Float64, λ::Float64)
    return prepare_interaction(InverseSquarePropagator(U.g, dim), dim, τ, λ)
end

function prepare_interaction(U::InverseSquarePropagator, dim::Int, ::Float64, λ::Float64)
    dim == U.dim || throw(ArgumentError("InverseSquarePropagator was prepared for dim = $(U.dim), got $dim"))
    isfinite(U.g / 2λ) || throw(ArgumentError("the coupling γ = g/(2λ) overflows at g = $(U.g), λ = $λ"))
    return U
end

is_exact_propagator(::InverseSquarePropagator) = true
has_virial(::InverseSquarePropagator) = true
has_pair_action_virial(::InverseSquarePropagator) = true
# g/r² is homogeneous of degree -2: a dilation of the link endpoints by a leaves the action a
# function of τ/a², so the scaling and the τ derivative cancel and the link virial vanishes
# (ADR 0072).
pair_action_virial(::InverseSquarePropagator, rr, rr′, dd, τ, λ) = 0.0

# Chebyshev coefficients of 1/Γ(1 + x) on [0, 1] in t = 2x - 1, the first one halved,
# computed in 512-bit arithmetic; the omitted terms are below 10⁻¹⁹.
const INVERSE_GAMMA_CHEBYSHEV = (
    1.063773007805262, -0.004985587286840036, -0.06419254361091582, 0.005065798640286087,
    0.0004166091387096889, -8.048141249784711e-5, 2.960011775188017e-6, 2.6897599644059546e-7,
    -3.3396463068683694e-8, 1.0896538645441867e-9, 5.13850186324227e-11, -6.600741004112952e-12,
    2.4769163034825414e-13, 2.2003907817225954e-15, -6.707186064779082e-16, 3.1317345823123396e-17,
    -3.9466113257658343e-19,
)

"""1/Γ(1 + x) for 0 ≤ x ≤ 1."""
inverse_gamma1(x::Float64) = clenshaw(INVERSE_GAMMA_CHEBYSHEV, 2x - 1)

# Debye polynomials u_k(p) = p^k Σ_j a_kj p^{2j}, j = 0..k, for k = 1..15, from the recurrence
# u_{k+1} = p²(1 - p²) u_k′/2 + (1/8) ∫₀^p (1 - 5t²) u_k dt in rational arithmetic; the k + 1
# coefficients of u_k follow those of u_{k-1}.
const DEBYE_COEFFICIENTS = (
    0.125, -0.20833333333333334,
    0.0703125, -0.4010416666666667, 0.3342013888888889,
    0.0732421875, -0.8912109375, 1.8464626736111112, -1.0258125964506173,
    0.112152099609375, -2.3640869140625, 8.78912353515625, -11.207002616222994, 4.669584423426247,
    0.22710800170898438, -7.368794359479632, 42.53499874538846, -91.81824154324002, 84.63621767460073, -28.212072558200244,
    0.5725014209747314, -26.491430486951554, 218.1905117442116, -699.5796273761325, 1059.9904525279999, -765.2524681411817, 212.57013003921713,
    1.7277275025844574, -108.09091978839466, 1200.9029132163525, -5305.646978613403, 11655.393336864534, -13586.550006434138, 8061.722181737309, -1919.457662318407,
    6.074042001273483, -493.915304773088, 7109.514302489364, -41192.65496889755, 122200.46498301746, -203400.17728041555, 192547.00123253153, -96980.59838863752, 20204.29133096615,
    24.380529699556064, -2499.8304818112097, 45218.76898136273, -331645.1724845636, 1.2683652733216248e6, -2.813563226586534e6, 3.763271297656404e6, -2.9980159185381066e6, 1.3117636146629772e6, -242919.18790055133,
    110.01714026924674, -13886.08975371704, 308186.4046126624, -2.7856181280864547e6, 1.3288767166421818e7, -3.756717666076335e7, 6.634451227472903e7, -7.410514821153265e7, 5.095260249266464e7, -1.9706819118432228e7, 3.284469853072038e6,
    551.3358961220206, -84005.43360302408, 2.2437681779224495e6, -2.447406272573873e7, 1.420629077975331e8, -4.958897842750303e8, 1.1068428168230145e9, -1.6210805521083372e9, 1.55359689957058e9, -9.394623596815784e8, 3.2557307418576574e8, -4.932925366450996e7,
    3038.090510922384, -549842.3275722887, 1.7395107553978164e7, -2.2510566188941526e8, 1.5592798648792574e9, -6.563293792619285e9, 1.79542137311556e10, -3.3026599749800724e10, 4.1280185579753975e10, -3.4632043388158775e10, 1.8688207509295826e10, -5.866481492051847e9, 8.147890961183121e8,
    18257.755474293175, -3.871833442572613e6, 1.4315787671888897e8, -2.167164983223795e9, 1.763473060683497e10, -8.786707217802327e10, 2.879006499061506e11, -6.453648692453765e11, 1.0081581068653821e12, -1.0983751560812233e12, 8.192186695485773e11, -3.990961752244665e11, 1.144982377320258e11, -1.4679261247695616e10,
    118838.42625678325, -2.9188388122220814e7, 1.2470092935127103e9, -2.1822927757529224e10, 2.0591450323241e11, -1.1965528801961816e12, 4.612725780849132e12, -1.2320491305598287e13, 2.334836404458184e13, -3.166708858478516e13, 3.056512551993532e13, -2.0516899410934438e13, 9.109341185239898e12, -2.406297900028504e12, 2.86464035717679e11,
    832859.3040162893, -2.3455796352225152e8, 1.1465754899448236e10, -2.2961937296824646e11, 2.4850009280340854e12, -1.663482472489248e13, 7.437312290867914e13, -2.3260483118893994e14, 5.230548825784446e14, -8.57461032982895e14, 1.0269551960827625e15, -8.894969398810265e14, 5.4273966498765975e14, -2.213496387025252e14, 5.417751075510605e13, -6.019723417234006e12,
)

# Regions of `scaled_besseli`, chosen against the power series in 512-bit arithmetic
# (derivations §19): the Debye expansion from ν = 15, whose first omitted term u₁₆/ν¹⁶ is
# below 7·10⁻¹⁶ there; below it the power series up to z = 10⁻⁴, Miller's recurrence up to
# z = 40 and the Hankel expansion beyond, whose terms grow at most by e^{ν²/(2z)} < 17 before
# they fall.
const DEBYE_ONSET = 15.0
const DEBYE_TERMS = 15
const SERIES_LIMIT = 1.0e-4
const MILLER_LIMIT = 40.0
const MILLER_MARGIN = 20

"""
    scaled_besseli(ν, z) -> Float64

e⁻ᶻ I_ν(z), the exponentially scaled modified Bessel function of the first kind, for ν ≥ 0
and z > 0, from Base alone. Measured against the power series in 512-bit arithmetic for
0 ≤ ν ≤ 1000 and z from the smallest subnormal number to 1000, it is within 5·10⁻¹⁵ of
1/√(2πz). Where the value is a normal floating-point number it is within 10⁻¹⁴ relative for
ν < 15; for ν ≥ 15 the rounding of the exponent of Debye's expansion grows with its magnitude,
to 4·10⁻¹⁴ relative down to e⁻⁵⁰/√(2πz) and 2.5·10⁻¹³ down to underflow.
"""
scaled_besseli(ν::Float64, z::Float64) = first(scaled_besseli_slope(ν, z))

"""
    scaled_besseli_slope(ν, z) -> (Ĩ, slope)

Ĩ = e⁻ᶻ I_ν(z), equal to [`scaled_besseli`](@ref PathIntegralMonteCarlo.scaled_besseli)`(ν, z)`, and its slope
z d/dz[√z Ĩ]/√z = (1/2 + ν - z) Ĩ_ν(z) + z Ĩ_{ν+1}(z), for ν ≥ 0 and z > 0, from Base alone:
with φ = √(2πz) Ĩ, the pair (φ, z φ′) is √(2πz) times it. Where Debye's and Hankel's
expansions apply (ν ≥ 15 or z > 40) the slope is their term-by-term derivative, since the
recurrence form cancels to (ν² + 1/4)/(2z) of its terms at large z. Measured against the power
series in 512-bit arithmetic for 0 ≤ ν ≤ 70 and 10⁻⁴ ≤ z ≤ 10⁴, the slope is within
10⁻¹⁴ of 1/√(2πz).
"""
@inline function scaled_besseli_slope(ν::Float64, z::Float64)
    ν >= DEBYE_ONSET && return debye_besseli(ν, z)
    z > MILLER_LIMIT && return hankel_besseli(ν, z)
    z < SERIES_LIMIT && return power_series_besseli(ν, z)
    return miller_besseli(ν, z)
end

# The first two terms of the power series, e⁻ᶻ (z/2)^ν/Γ(1 + ν) [1 + (z/2)²/(ν + 1)], for
# ν < 15 and z < 10⁻⁴, where the omitted terms are below (z/2)⁴/(2(ν + 1)(ν + 2)) < 2·10⁻¹⁸
# of the sum. There Miller's recurrence, whose values grow by 2(k + m)/z per order, loses
# accuracy (6·10⁻¹⁴ relative at z = 10⁻¹²) and overflows near z = 10⁻⁶⁰. With n = ⌊ν⌋ and
# m = ν - n, 1/Γ(1 + ν) = 1/(Γ(1 + m) Π_{j ≤ n} (m + j)); (z/2)^ν is formed as z^ν 2^{-ν},
# since z/2 rounds to zero at the smallest subnormal z. With q = (z/2)²/(ν + 1), the slope is
# (1/2 + ν - z) Ĩ_ν plus 2q times the leading term.
@inline function power_series_besseli(ν::Float64, z::Float64)
    n = floor(Int, ν)
    m = ν - n
    inverse_gamma = inverse_gamma1(m)
    for j in 1:n
        inverse_gamma /= m + j
    end
    q = (z / 2)^2 / (ν + 1)
    leading = exp(-z) * z^ν * exp2(-ν) * inverse_gamma
    I = leading * (1 + q)
    return I, (0.5 + ν - z) * I + 2q * leading
end

# Debye's uniform expansion for large ν: with s = √(ν² + z²) and p = ν/s,
# e⁻ᶻ I_ν(z) = exp(ν²/(s + z) + ν ln(z/(ν + s))) Σ_k u_k(p)/ν^k / √(2πs). The exponent has
# z d/dz = ν²/(s + z), √(z/s) has z d/dz ln = p²/2, and z dp/dz = -p(1 - p²) with
# 1 - p² = (z/s)², so with u_k = p^k Σ_j a_kj p^{2j} the slope is Ĩ_ν (p²/2 + ν²/(s + z))
# minus the prefactor times (z/s)² Σ_k p^k (k Σ_j a_kj p^{2j} + 2 Σ_j j a_kj p^{2j})/ν^k.
@inline function debye_besseli(ν::Float64, z::Float64)
    s = sqrt(ν^2 + z^2)
    p = ν / s
    p2 = p^2
    series, pk, νk = 1.0, 1.0, 1.0
    dseries = 0.0                   # Σ_k p d/dp [u_k(p)]/ν^k
    last = 0                        # index of the last coefficient of u_{k-1}
    for k in 1:DEBYE_TERMS
        pk *= p
        νk *= ν
        # |Σ_j a_kj p^{2j}| is largest at p = 0, where it is a_k0, and a_k0 grows by less than
        # 7.1 per order: from ν = 15 on, every remaining term is below a_k0 p^k/ν^k. Once that
        # is below 6·10⁻¹⁸, under half an ulp of the series (≥ 0.99), adding them would not
        # change it
        DEBYE_COEFFICIENTS[last + 1] * pk < 6.0e-18 * νk && break
        poly, dpoly = 0.0, 0.0      # Σ_j a_kj p^{2j} and Σ_j 2j a_kj p^{2j}
        for j in (last + k + 1):-1:(last + 1)
            poly = muladd(poly, p2, DEBYE_COEFFICIENTS[j])
            dpoly = muladd(dpoly, p2, 2(j - last - 1) * DEBYE_COEFFICIENTS[j])
        end
        last += k + 1
        series += pk * poly / νk
        dseries += pk * muladd(k, poly, dpoly) / νk
    end
    prefactor = exp(ν^2 / (s + z) + ν * log(z / (ν + s))) / sqrt(2π * s)
    I = prefactor * series
    return I, I * (p2 / 2 + ν^2 / (s + z)) - prefactor * (z / s)^2 * dseries
end

# Hankel's expansion for large z: e⁻ᶻ I_ν(z) = Σ_k (-1)^k a_k(ν) z^{-k} / √(2πz) with
# a_k = Π_{j ≤ k} (4ν² - (2j - 1)²)/(8j). The terms may grow up to k ≈ ν; past it the sum
# stops at the first term below 10⁻¹⁷ of the sum or where the terms grow again. The omitted
# exponentially small part is below e⁻⁸⁰ for z > 40. The slope is
# Σ_k (-1)^k (-k) a_k z^{-k}/√(2πz), summed over the same terms.
@inline function hankel_besseli(ν::Float64, z::Float64)
    μ = 4ν^2
    term, series, slope = 1.0, 1.0, 0.0
    for k in 1:500
        next = -term * (μ - (2k - 1)^2) / (8k * z)
        past = k > ν + 1
        past && abs(next) > abs(term) && break
        term = next
        series += term
        slope -= k * term
        past && abs(term) < 1.0e-17 * abs(series) && break
    end
    scale = sqrt(2π * z)
    return series / scale, slope / scale
end

# Miller's backward recurrence f_{k-1} = f_{k+1} + 2(k + m)/z f_k over the orders k + m,
# n = ⌊ν⌋, m = ν - n, from k = K = n + ⌈z⌉ + MILLER_MARGIN with f_{K+1} = 0, normalised by
# Σ_k b_k I_{k+m}(z) = eᶻ (z/2)^m/Γ(1 + m), b₀ = 1, b_k = 2(k + m) Γ(k + 2m)/(k! Γ(1 + 2m)),
# the Gegenbauer expansion of eᶻ, whose terms are all positive. The coefficients
# c_k = Γ(k + 2m)/(k! Γ(1 + 2m)) are carried down relative to c_K and fixed by c₁ = 1 at the
# end; the values are rescaled before they overflow. The slope takes Ĩ_{ν+1} = Ĩ_ν f_{n+1}/f_n;
# its terms cancel by at most a factor of order z ≤ 40 here.
@inline function miller_besseli(ν::Float64, z::Float64)
    n = floor(Int, ν)
    m = ν - n
    K = n + ceil(Int, z) + MILLER_MARGIN
    twoz = 2 / z
    c = 1.0                         # c_k/c_K
    f, f′ = 1.0, 0.0                # f_k and f_{k+1}, from k = K
    upper = 2(K + m) * f            # Σ_{k ≥ 1} 2(k + m) f_k c_k/c_K
    fn, ratio = 0.0, 0.0            # f_n and f_{n+1}/f_n
    for k in K:-1:2
        f, f′ = muladd(twoz * (k + m), f, f′), f   # f is now f_{k-1}
        c *= k / (k - 1 + 2m)
        upper = muladd(2(k - 1 + m) * c, f, upper)
        k - 1 == n && (fn = f; ratio = f′ / f)
        if f > 1.0e250
            f, f′, upper, fn = f * 1.0e-250, f′ * 1.0e-250, upper * 1.0e-250, fn * 1.0e-250
        end
    end
    f0 = muladd(twoz * (1 + m), f, f′)
    n == 0 && (fn = f0; ratio = f / f0)
    I = fn / (f0 + upper / c) * (z / 2)^m * inverse_gamma1(m)
    return I, (0.5 + ν - z + z * ratio) * I
end

# z = |r||r′|/(2σ) and z(1 - c) = (|r - r′|² - (|r| - |r′|)²)/(4σ) ≥ 0 of a link, c = r̂·r̂′.
@inline function partial_wave_arguments(rr, rr′, dd, σ)
    r, r′ = sqrt(rr), sqrt(rr′)
    return r * r′ / (2σ), max(0.0, dd - (r - r′)^2) / (4σ)
end

# ρ/ρ₀ and, if `derivative`, ∂(ρ/ρ₀)/∂z at fixed c, in d = 2 or 3 dimensions (see
# `InverseSquareInteraction`): A e^{z(1 - c)} Σ_ℓ w_ℓ Q_ℓ(c) Ĩ_νℓ(z) with Q_ℓ = T_ℓ,
# w_ℓ = 2 - δ_ℓ0 and A = 1 for d = 2, and Q_ℓ = P_ℓ, w_ℓ = 2ℓ + 1 and A = √(π/(2z)) for
# d = 3. With μ = (d - 2)/2 and s = z d/dz[√z Ĩ_ν]/√z, the derivative is
# ∂_z [A e^{z(1 - c)} Ĩ_ν] = A e^{z(1 - c)} [s/z + (1 - (μ + 1/2)/z - c) Ĩ_ν].
# |Q_ℓ| ≤ 1, so w_ℓ Ĩ_νℓ bounds each term; past ℓ + μ = √z the bounds fall faster than
# geometrically, and the sum stops at the first one at most 10⁻¹⁷ of their running sum. It
# stops for every finite z > 0 and finite γ, which `prepare_interaction` requires: at fixed z
# the exponent of Debye's expansion falls without bound as ν grows, so Ĩ_ν(z) is zero from a
# finite ν on, and a bound of zero meets the test at any running sum, also where the bounds
# are subnormal and 10⁻¹⁷ of their sum rounds to zero (a strong coupling at small z). Where
# every bound is zero the ratio is zero, a link of zero weight.
function partial_wave_sum(dim::Int, γ::Float64, z::Float64, spread::Float64, derivative::Bool)
    μ = dim == 2 ? 0.0 : 0.5
    c = clamp(1 - spread / z, -1.0, 1.0)
    S, dS, magnitude = 0.0, 0.0, 0.0
    Q, Qprev = 1.0, 0.0             # Q_ℓ and Q_{ℓ-1}
    ℓ = 0
    while true
        ν = sqrt((ℓ + μ)^2 + γ)
        I, slope = scaled_besseli_slope(ν, z)
        w = dim == 2 ? (ℓ == 0 ? 1.0 : 2.0) : 2ℓ + 1.0
        S += w * Q * I
        derivative && (dS += w * Q * (slope / z + (1 - (μ + 0.5) / z - c) * I))
        magnitude += w * I
        ℓ + μ >= sqrt(z) && w * I <= 1.0e-17 * magnitude && break
        Qnext = dim == 2 ? (ℓ == 0 ? c : 2c * Q - Qprev) : ((2ℓ + 1) * c * Q - ℓ * Qprev) / (ℓ + 1)
        Q, Qprev = Qnext, Q
        ℓ += 1
    end
    A = (dim == 2 ? 1.0 : sqrt(π / (2z))) * exp(spread)
    return A * S, A * dS
end

# ρ/ρ₀ and, if `derivative`, ∂(ρ/ρ₀)/∂z of a link; 0 where the propagator vanishes: at
# contact, and in one dimension on a link that crosses it.
function inverse_square_ratio(U::InverseSquarePropagator, rr, rr′, dd, τ, λ, derivative::Bool)
    γ = U.g / (2λ)
    z, spread = partial_wave_arguments(rr, rr′, dd, 2λ * τ)
    z > 0 || return 0.0, 0.0
    U.dim == 1 || return partial_wave_sum(U.dim, γ, z, spread, derivative)
    rr + rr′ > dd || return 0.0, 0.0     # x x′ < 0: the link crosses contact
    ν = sqrt(0.25 + γ)
    I = scaled_besseli(ν, z)
    A = sqrt(2π * z)
    dF = derivative ? A * (scaled_besseli(ν + 1, z) + ((ν + 0.5) / z - 1) * I) : 0.0
    return A * I, dF
end

# The repulsion holds ρ/ρ₀ in [0, 1] (Feynman-Kac): a ratio rounded above 1 is 1, and one
# rounded to zero or below is a link of zero weight.
function pair_action(U::InverseSquarePropagator, rr, rr′, dd, τ, λ)
    F, _ = inverse_square_ratio(U, rr, rr′, dd, τ, λ, false)
    return F > 0 ? log(min(F, 1.0)) : -Inf
end

# ∂_τ ln(ρ/ρ₀) = (∂_z F/F) ∂z/∂τ with z = |r||r′|/(4λτ) at fixed c, so ∂z/∂τ = -z/τ. It is the
# derivative of the action as `pair_action` evaluates it: 0 where the ratio is held at 1, and
# 0 on a link of zero weight, which is never sampled.
function pair_action_derivative(U::InverseSquarePropagator, rr, rr′, dd, τ, λ)
    F, dF = inverse_square_ratio(U, rr, rr′, dd, τ, λ, true)
    0 < F <= 1 || return 0.0
    z, _ = partial_wave_arguments(rr, rr′, dd, 2λ * τ)
    return -(z / τ) * dF / F
end
