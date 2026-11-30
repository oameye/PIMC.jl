# Exact finite-M references for the primitive action, and correlated-error estimation.
#
# Units ħ = m = 1 (λ = 1/2), harmonic trap V = r²/2. A Gaussian ring polymer mode with mass
# m and frequency ω has action Σⱼ [m (xⱼ₊₁ - xⱼ)²/2τ + τ m ω² xⱼ²/2]; its partition function,
# energy and ⟨x²⟩ depend on the boundary condition only through the mode angles θ:
# periodic θₖ = 2πk/M (closed ring), antiperiodic θₖ = (2k+1)π/M (ring closed onto -x).
using Statistics: mean, var

periodic(M) = (2π * k / M for k in 0:(M - 1))
antiperiodic(M) = ((2k + 1) * π / M for k in 0:(M - 1))

mode_lnz(θs, τ, ω) = -0.5 * sum(log(2 - 2cos(θ) + (τ * ω)^2) for θ in θs)
mode_energy(θs, τ, ω, M) = (τ * ω^2 / M) * sum(1 / (2 - 2cos(θ) + (τ * ω)^2) for θ in θs)
mode_x2(θs, τ, ω, M, m) = (1 / M) * sum(τ / (m * (2 - 2cos(θ) + (τ * ω)^2)) for θ in θs)

"""Exact finite-M energy of one particle in a d-dimensional harmonic trap."""
exact_energy_1(β, M, d) = d * mode_energy(periodic(M), β / M, 1.0, M)

"""Two distinguishable particles in the trap: no exchange."""
exact_energy_2boltzmannons(β, M, d) = 2 * exact_energy_1(β, M, d)

# Two particles in the trap with pair potential U = κ r²/2, r = r₁ - r₂, separate into a
# centre of mass (mass 2, ω = 1, always periodic) and a relative coordinate (mass 1/2,
# ω² = 1 + 2κ), which is periodic for the identity and antiperiodic for the exchange.
relative_ω(κ) = sqrt(1 + 2κ)

"""Probability of the exchanged permutation for two bosons."""
function exchange_probability(β, M, d, κ = 0.0)
    τ, ω = β / M, relative_ω(κ)
    a = d * mode_lnz(periodic(M), τ, ω)
    b = d * mode_lnz(antiperiodic(M), τ, ω)
    return 1 / (1 + exp(a - b))
end

"""Exact finite-M energy of two particles in the trap with pair potential κ r²/2."""
function exact_energy_2(β, M, d; κ = 0.0, bosons::Bool)
    τ, ω = β / M, relative_ω(κ)
    E_com = d * mode_energy(periodic(M), τ, 1.0, M)
    E_per = d * mode_energy(periodic(M), τ, ω, M)
    bosons || return E_com + E_per
    p = exchange_probability(β, M, d, κ)
    return E_com + (1 - p) * E_per + p * d * mode_energy(antiperiodic(M), τ, ω, M)
end

exact_energy_2bosons(β, M, d) = exact_energy_2(β, M, d; bosons = true)

"""Exact finite-M ⟨|r₁ - r₂|²⟩ for two particles with pair potential κ r²/2."""
function exact_pair_r2(β, M, d; κ = 0.0, bosons::Bool)
    τ, ω = β / M, relative_ω(κ)
    x2_per = d * mode_x2(periodic(M), τ, ω, M, 0.5)
    bosons || return x2_per
    p = exchange_probability(β, M, d, κ)
    return (1 - p) * x2_per + p * d * mode_x2(antiperiodic(M), τ, ω, M, 0.5)
end

"""
    binned_error(x) -> (mean, error)

Standard error of the mean of a correlated series by blocking: the largest
block-mean standard error over block sizes that keep at least 32 blocks.
"""
function binned_error(x::AbstractVector{<:Real})
    err = sqrt(var(x) / length(x))
    b = 2
    while length(x) ÷ b >= 32
        nblocks = length(x) ÷ b
        blocks = [mean(@view x[((i - 1) * b + 1):(i * b)]) for i in 1:nblocks]
        err = max(err, sqrt(var(blocks) / nblocks))
        b *= 2
    end
    return mean(x), err
end

"""`true` when an estimate `(value, error)` lies within `nσ` standard errors of `exact`."""
agrees(est, exact; nσ = 4) = abs(est[1] - exact) < nσ * est[2]
