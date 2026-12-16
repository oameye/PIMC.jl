# Order of the Trotter error. At fixed β the finite-M energy differs from the continuum
# limit by a power of the time step, E_M - E_∞ ∝ τ^p for τ → 0, with p = 2 for the primitive
# action. The sampled energies are compared with the exact finite-M value at every τ, and
# the exponent fitted to their distance from the continuum limit is compared with p.
#
# A case is (name, order, build, exact finite-M energy, continuum energy); an action of
# another order adds its own case.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))

"""
Weighted least-squares slope of ln|E - E∞| against ln τ with its standard error, from
energies `(value, error)`; the error of a logarithm is error/|E - E∞|.
"""
function fitted_exponent(τs, energies, E∞)
    x = log.(τs)
    y = [log(abs(E - E∞)) for (E, _) in energies]
    w = [((E - E∞) / σ)^2 for (E, σ) in energies]
    x̄, ȳ = sum(w .* x) / sum(w), sum(w .* y) / sum(w)
    sxx = sum(w .* (x .- x̄) .^ 2)
    return sum(w .* (x .- x̄) .* (y .- ȳ)) / sxx, 1 / sqrt(sxx)
end

const β, dim = 4.0, 2
const cases = (
    (
        name = "primitive", order = 2, Ms = (4, 6, 8, 12),
        build = (M, seed) -> System(HarmonicTrap(1.0); N = 1, M, β, L = 200.0, dim, λ = 0.5, seed, initial_extent = 2.0),
        exact = M -> exact_energy_1(β, M, dim),
        continuum = dim / (2 * tanh(β / 2)),
    ),
)

@testset "Trotter error of the $(case.name) action is of order $(case.order)" for case in cases
    τs = [β / M for M in case.Ms]
    energies = map(enumerate(case.Ms)) do (i, M)
        s = case.build(M, 50 + i)
        Et, Ev = sample!(s, canonical_moves(s), (ThermodynamicEnergy(s), VirialEnergy(s)); steps = 3_000_000)
        @info "$(case.name), M = $M" exact = case.exact(M) thermodynamic = estimate(Et) virial = estimate(Ev)
        @test agrees(estimate(Et), case.exact(M))
        @test agrees(estimate(Ev), case.exact(M))
        Tuple(estimate(Ev))
    end
    # the exact energies approach the continuum with the stated order
    fine = (case.exact(128) - case.continuum) / (case.exact(256) - case.continuum)
    @test log2(fine) ≈ case.order atol = 0.01
    # The sampled range has time steps large enough to resolve the error, where the exact
    # exponent is still somewhat below the order. The sampled exponent agrees with the exact
    # one and is sharp enough to exclude the neighbouring orders.
    reference, _ = fitted_exponent(τs, [(case.exact(M), σ) for (M, (_, σ)) in zip(case.Ms, energies)], case.continuum)
    exponent, error = fitted_exponent(τs, energies, case.continuum)
    @info "$(case.name): fitted exponent" exponent error reference
    @test abs(reference - case.order) < 0.25
    @test abs(exponent - reference) < 4 * error
    @test error < 0.2
end
