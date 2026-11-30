# Exact finite-M reference energies and correlated-error estimation.
using Statistics: mean, var

# Primitive-action ring polymer of `M` beads at time step τ, one dimension:
#   ln z = -½ Σₖ ln(2 - 2cos(2πk/M) + τ²)
# and its β-derivative at fixed bead count of the *physical* ring, τ = β/M₀.
lnz(M, τ) = -0.5 * sum(log(2 - 2cos(2π * k / M) + τ^2) for k in 0:(M - 1))
dlnz_dβ(M, τ, M₀) = -(τ / M₀) * sum(1 / (2 - 2cos(2π * k / M) + τ^2) for k in 0:(M - 1))

"""Exact finite-M energy of one particle in a d-dimensional harmonic trap (primitive action)."""
exact_energy_1(β, M, d) = -d * dlnz_dβ(M, β / M, M)

"""Exact finite-M energy of two bosons in a d-dimensional harmonic trap (primitive action)."""
function exact_energy_2bosons(β, M, d)
    τ = β / M
    a, da = 2d * lnz(M, τ), 2d * dlnz_dβ(M, τ, M)          # identity permutation
    b, db = d * lnz(2M, τ), d * dlnz_dβ(2M, τ, M)           # exchange: one ring of 2M beads
    wa = 1 / (1 + exp(b - a))
    return -(wa * da + (1 - wa) * db)
end

"""Two distinguishable particles: no exchange term."""
exact_energy_2boltzmannons(β, M, d) = 2 * exact_energy_1(β, M, d)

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
