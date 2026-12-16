# Two particles with the 2D contact pair propagator in a harmonic trap against the exact
# two-body spectrum. The propagator is exact for the relative problem in free space, so at
# small τ only the trap's primitive-action error remains, far below the statistical error.
# The coupling keeps a/ℓ ≪ 1 and a/√(2λτ) ≪ 1, where the negative part of the upper-branch
# propagator is a negligible fraction of its scattering correction (docs/derivations.md §10).
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "contact.jl"))

@testset "contact interaction, bosons (g0 = 1)" begin
    E, Pex = contact_run(1.0, (Displace(1.0), Reshape(10), Permute(10)), 82)
    exact, exact_ex = exact_contact_energy(1.0, 1.0; bosons = true), exact_contact_exchange(1.0, 1.0)
    @info "contact g0=1 bosons" E exact Pex exact_ex
    @test agrees(E, exact)
    @test agrees(Pex, exact_ex)
    @test !agrees(Pex, exact_contact_exchange(1.0, 1.0e-3))   # differs from the free exchange
end
