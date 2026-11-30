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

@testset "contact interaction, bosons (g0 = 1)" begin
    E, Pex = contact_run(1.0, (CenterOfMass(1.0), Reshape(10), Swap(10)), 82)
    exact, exact_ex = exact_contact_energy(1.0, 1.0; bosons = true), exact_contact_exchange(1.0, 1.0)
    @info "contact g0=1 bosons" E exact Pex exact_ex
    @test agrees(E, exact)
    @test agrees(Pex, exact_ex)
    @test !agrees(Pex, exact_contact_exchange(1.0, 1.0e-3))   # differs from the free exchange
end
