# Exact finite-M references for the inverse-square interaction g/r² between two particles in
# HarmonicTrap(1.0) with λ = 1/2, none of which evaluates the package's pair action.
#
# The sampled weight of two particles is the product of the exact relative propagator, the
# free centre-of-mass link and the primitive trap action. V(x₁) + V(x₂) = X² + r²/4 with X
# the centre of mass, so the weight factorises into a centre-of-mass ring polymer of frequency
# 1 (`mode_energy` in references.jl) and a relative chain with the transfer kernel
# K(r, r′) = e^{-τr²/8} ρ(r, r′; τ) e^{-τr′²/8} (σ = τ). In partial wave ℓ the radial kernel is
# a Gaussian times I_νℓ(rr′/(2τ)), νℓ = √((ℓ + (d - 2)/2)² + γ), γ = g/(2λ) = g, and kernels
# of this form compose by Weber's integral
# ∫₀^∞ e^{-pt²} I_ν(at) I_ν(bt) t dt = e^{(a² + b²)/(4p)} I_ν(ab/(2p))/(2p), which acts on
# Gaussians as the one-dimensional kernel does. The radial eigenfunctions are
# r^{ν+1/2} e^{-r²/(4ℓ²)} L_n^ν(...), and the eigenvalues t^{2n + ν + 1}, with t = e^{-η} and
# cosh η = 1 + τ²/2 those of the one-dimensional primitive oscillator, t^{n + 1/2} (at ν = ±1/2
# they are its even and odd states). The ν-independent prefactor is 1: the one-dimensional
# kernel N e^{-A(x² + x′²) + Bxx′} with N = (4πτ)^{-1/2}, B = 1/(2τ) has eigenvalues
# N √(2π/B) t^{n+1/2} = t^{n+1/2} (Mehler's formula).

"""
    inverse_square_channels(g, d) -> Vector of (ν, degeneracy, parity)

The relative partial waves of two particles with g/r² in `d` dimensions at λ = 1/2, up to
ℓ = 400 (more than any relative weight needs at β ≥ 0.1): in one dimension the even and odd
wave, both of order √(1/4 + γ); in two the waves m ≥ 0 with degeneracy 2 for m > 0; in three
the waves ℓ with degeneracy 2ℓ + 1. `parity` is (-1)^ℓ, the sign of the exchange.
"""
function inverse_square_channels(g, d)
    γ = g   # g/(2λ) at λ = 1/2
    d == 1 && return [(sqrt(0.25 + γ), 1, 1), (sqrt(0.25 + γ), 1, -1)]
    μ = (d - 2) / 2
    return [(sqrt((ℓ + μ)^2 + γ), d == 2 ? (ℓ == 0 ? 1 : 2) : 2ℓ + 1, iseven(ℓ) ? 1 : -1) for ℓ in 0:400]
end

"""
    trapped_inverse_square_pair(g, β, M, d; bosons) -> (; energy, exchange)

Exact finite-M energy and exchange probability of two particles with g/r² in
HarmonicTrap(1.0) at λ = 1/2 in `d` dimensions, for the exact relative propagator and the
primitive trap action. The relative chain of partial wave ℓ has
Zℓ = Σₙ t^{M(2n + νℓ + 1)} = t^{M(νℓ + 1)}/(1 - t^{2M}); the identity permutation weighs
Z₁ = Σ deg Zℓ and the exchange, which closes the chain onto -r, Zₓ = Σ (-1)^ℓ deg Zℓ. The
energy is -∂ ln Z/∂β at fixed M, with ∂ ln Zℓ/∂τ = -M η′ (νℓ + 1 + 2t^{2M}/(1 - t^{2M})),
η′ = τ/sinh η, plus d centre-of-mass modes.
"""
function trapped_inverse_square_pair(g, β, M, d; bosons::Bool)
    τ = β / M
    η = acosh(1 + τ^2 / 2)
    dη = τ / sinh(η)
    q = exp(-2M * η)
    Z, dZ, Zx = 0.0, 0.0, 0.0
    for (ν, deg, parity) in inverse_square_channels(g, d)
        Zℓ = exp(-M * η * (ν + 1)) / (1 - q)
        weight = bosons ? deg * (1 + parity) : deg   # Z₁ + Zₓ for bosons, Z₁ otherwise
        Z += weight * Zℓ
        dZ += weight * Zℓ * (-M * dη) * (ν + 1 + 2q / (1 - q))
        Zx += parity * deg * Zℓ
    end
    energy = -dZ / (M * Z) + d * mode_energy(periodic(M), τ, 1.0, M)
    return (; energy, exchange = bosons ? Zx / Z : 0.0)
end
