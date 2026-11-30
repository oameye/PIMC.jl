# Two particles with the 2D contact pair propagator in a harmonic trap against the exact
# two-body spectrum. The propagator is exact for the relative problem in free space, so at
# small τ only the trap's primitive-action error remains, far below the statistical error.
# The coupling keeps a/ℓ ≪ 1, where the upper-branch propagator is positive.
using PIMC, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "contact.jl"))

function contact_run(g0, moves, seed)
    β, M, λ = 1.0, 20, 0.5
    U = ContactInteraction2D(g0; τ = β / M, λ, rmax = 2.5, ngrid = 160)
    s = System(HarmonicTrap(1.0), U; N = 2, M, β, L = 8.0, λ, seed, initial_extent = 2.0)
    energy, cycles = Energy(), PermutationCycles(s)
    thermalise!(s, moves, 50_000)
    run!(s, moves, 3_000_000, (energy, cycles); every = 10)
    return estimate(energy), estimate(cycles)
end

@testset "contact interaction, distinguishable (g0 = 2)" begin
    E, _ = contact_run(2.0, (CenterOfMass(1.0), Reshape(10)), 81)
    exact = exact_contact_energy(1.0, 2.0; bosons = false)
    @info "contact g0=2 distinguishable" E exact free = 2 / tanh(0.5)
    @test agrees(E, exact)
    @test !agrees(E, 2 / tanh(0.5))            # the interaction is resolved
end
