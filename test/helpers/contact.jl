# Exact two-body reference for the 2D contact interaction in an isotropic trap (ω = 1,
# λ = 1/2, so the relative motion has μ = 1/2 and oscillator length ℓ = √2). The s-wave
# levels of the upper branch, E = 2ν + 1, solve ψ(-ν) = 2 ln(ℓ/a) - 2γ with ν ∈ (n, n+1)
# (Busch et al. 1998, with the zero-energy solution ln(r/a)); the deep dimer is excluded,
# as in the pair propagator. Levels with m ≠ 0 are unshifted: E = 2nᵣ + |m| + 1.
using SpecialFunctions: digamma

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
