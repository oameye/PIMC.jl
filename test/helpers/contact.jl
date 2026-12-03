# Exact two-body reference for the 2D contact interaction in an isotropic trap (ω = 1,
# λ = 1/2, so the relative motion has μ = 1/2 and oscillator length ℓ = √2). The s-wave
# levels of the upper branch, E = 2ν + 1, solve ψ(-ν) = 2 ln(ℓ/a) - 2γ with ν ∈ (n, n+1)
# (Busch et al. 1998, with the zero-energy solution ln(r/a)); the deep dimer is excluded,
# as in the pair propagator. Levels with m ≠ 0 are unshifted: E = 2nᵣ + |m| + 1.
using SpecialFunctions: digamma, besselj0, bessely0

function contact_swave_levels(a; nmax = 400)
    rhs = 2log(sqrt(2.0) / a) - 2Base.MathConstants.eulergamma
    return map(0:nmax) do n
        lo, hi = n + 1.0e-14, n + 1 - 1.0e-14      # ψ(-ν) decreases in ν on (n, n+1)
        for _ in 1:200
            mid = (lo + hi) / 2
            digamma(-mid) > rhs ? (lo = mid) : (hi = mid)
        end
        lo + hi + 1
    end
end

# Relative-motion sums over even and odd m: (z_even, z_odd, Σ_even E e^{-βE}, Σ_odd E e^{-βE}).
function contact_relative_sums(β, g0; nmax = 400)
    ze, zo, Ee, Eo = 0.0, 0.0, 0.0, 0.0
    for E in contact_swave_levels(exp(-2π / g0); nmax)
        w = exp(-β * E)
        ze += w
        Ee += E * w
    end
    for m in 1:nmax, nr in 0:nmax
        E = 2nr + m + 1
        w = 2exp(-β * E)
        iseven(m) ? (ze += w; Ee += E * w) : (zo += w; Eo += E * w)
    end
    return ze, zo, Ee, Eo
end

"""Total energy of two trapped particles with contact coupling g0, continuum limit."""
function exact_contact_energy(β, g0; bosons)
    ze, zo, Ee, Eo = contact_relative_sums(β, g0)
    relative = bosons ? Ee / ze : (Ee + Eo) / (ze + zo)
    return relative + 1 / tanh(β / 2)    # centre of mass: mass 2, ω = 1, two dimensions
end

"""Probability of the exchanged permutation for two bosons, Tr(P e^{-βH})/(Tr e^{-βH} + Tr(P e^{-βH}))."""
function exact_contact_exchange(β, g0)
    ze, zo, _, _ = contact_relative_sums(β, g0)
    return (ze - zo) / (2ze)
end

"""
ThermodynamicEnergy and exchange-cycle estimates for two particles with coupling `g0` in the unit trap
at β = 1, M = 20, the setting of the contact scenario tests.
"""
function contact_run(g0, moves, seed)
    β, M, λ = 1.0, 20, 0.5
    U = ContactInteraction2D(g0; rmax = 2.5, ngrid = 160)
    s = System(HarmonicTrap(1.0), U; N = 2, M, β, L = 16.0, λ, seed, initial_extent = 2.0)
    energy, cycles = ThermodynamicEnergy(s), PermutationCycles(s)
    thermalise!(s, moves; steps = 50_000)
    measure!(s, moves, (energy, cycles); steps = 3_000_000, every = 10)
    return estimate(energy), estimate(cycles)
end

"""
Scattering correction T(r1, r2; σ) of the 2D contact propagator in the relative coordinate,
from the s-wave scattering states ψ_k = cos δ J0(kr) - sin δ Y0(kr) with
tan δ = 1/((2/π)(γ + ln(ka/2))): T = (1/2π) ∫ k dk e^{-σk²} (ψ_k(r1) ψ_k(r2) - J0(kr1) J0(kr2)).
Composite Simpson rule in q = √k up to e^{-σk²} = e^{-40}, independent of the package's
adaptive quadrature.
"""
function contact_scattering_reference(g0, σ, r1, r2; n = 8000)
    lna = -2π / g0
    f(q) = begin
        k = q^2
        k == 0 && return 0.0
        t = 1 / ((2 / π) * (Base.MathConstants.eulergamma + log(k / 2) + lna))
        c2, sc, s2 = 1 / (1 + t^2), t / (1 + t^2), t^2 / (1 + t^2)
        j1, j2, y1, y2 = besselj0(k * r1), besselj0(k * r2), bessely0(k * r1), bessely0(k * r2)
        2q * k * exp(-σ * k^2) * ((c2 - 1) * j1 * j2 - sc * (j1 * y2 + y1 * j2) + s2 * y1 * y2) / (2π)
    end
    Q = (40 / σ)^(1 / 4)
    h = Q / n
    return h / 3 * (f(0.0) + f(Q) + sum((isodd(i) ? 4 : 2) * f(i * h) for i in 1:(n - 1)))
end
