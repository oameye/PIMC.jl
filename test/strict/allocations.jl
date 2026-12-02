# Gate 4: the steady-state Monte Carlo path allocates nothing, proven over every code path by
# AllocCheck through StrictModeTest. Covers the bridge sampler, the action terms of every
# potential and interaction, each move alone, each measurement, and a full sweep with
# measurements, for every workload. Throw branches (argument validation) are exempt.
# Run: julia --project=test/strict test/strict/allocations.jl
using PIMC, StrictMode, StrictModeTest, Test
using PIMC: measure!, potential, virial, pair_action, pair_action_derivative, levy_bridge!, prepare_interaction
using Random: Xoshiro
include(joinpath(@__DIR__, "..", "..", "workloads", "workloads.jl"))

@testset "bridge sampler" begin
    rng, bridge = Xoshiro(1), zeros(2, 11)
    @test (@test_noalloc levy_bridge!(rng, bridge, 4.0, 0.1, 0.5); true)
end

@testset "action terms" begin
    x = [0.3, -0.2]
    for V in (FreeSpace(), HarmonicTrap(1.0), OpticalLattice(4.0, IntegerLattice.N25))
        @test (@test_noalloc potential(V, x); true)
        @test (@test_noalloc virial(V, x); true)
    end
    for U in (NoInteraction(), HarmonicPair(2.0), prepare_interaction(ContactInteraction2D(1.0; rmax = 3.0, ngrid = 16), 2, 0.1, 0.5))
        @test (@test_noalloc pair_action(U, 0.5, 0.6, 0.02, 0.1, 0.5); true)
        @test (@test_noalloc pair_action_derivative(U, 0.5, 0.6, 0.02, 0.1, 0.5); true)
    end
end

@testset "workload $name" for (name, build) in pairs(WORKLOADS)
    s, moves, measurements = thermalised(build; steps = 2_000)
    for i in eachindex(moves)
        # a lone move cannot close an open worm; the proof is static, so the sector the run
        # starts in does not change what it covers
        while sector(s) != Sector.Z
            run!(s, moves, 1, ())
        end
        weights = ntuple(k -> k == i ? 1.0 : 0.0, length(moves))
        @test (@test_noalloc run!(s, moves, 100, (); weights); true)
    end
    for m in measurements
        @test (@test_noalloc measure!(m, s); true)
    end
    @test (@test_noalloc run!(s, moves, 100, measurements); true)
    @test (@test_noalloc thermalise!(s, moves, 100); true)
end
