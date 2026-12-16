# Two particles with the 2D contact pair propagator in a harmonic trap against the exact
# two-body spectrum. The propagator is exact for the relative problem in free space, so at
# small τ only the trap's primitive-action error remains, far below the statistical error.
# The coupling keeps a/ℓ ≪ 1 and a/√(2λτ) ≪ 1, where the negative part of the upper-branch
# propagator is a negligible fraction of its scattering correction (docs/derivations.md §10).
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "contact.jl"))

@testset "contact interaction, distinguishable (g0 = 2)" begin
    E, _ = contact_run(2.0, (Displace(1.0), Reshape(10)), 81)
    exact = exact_contact_energy(1.0, 2.0; bosons = false)
    @info "contact g0=2 distinguishable" E exact free = 2 / tanh(0.5)
    @test agrees(E, exact)
    @test !agrees(E, 2 / tanh(0.5))            # the interaction is resolved
end
