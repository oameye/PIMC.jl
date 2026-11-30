using PIMC, Test
include(joinpath(@__DIR__, "..", "..", "workloads", "workloads.jl"))

@testset "Configuration invariants hold after every workload" begin
    @testset "$name" for (name, build) in pairs(WORKLOADS)
        s, moves, measurements = build(; seed = 7)
        @test PIMC.check_invariants(s)
        thermalise!(s, moves, 2_000)
        run!(s, moves, 2_000, measurements)
        @test PIMC.check_invariants(s)
    end
end

@testset "check_invariants detects a stale cache" begin
    s, moves, _ = trap_N1_M10(; seed = 3)
    positions(s)[1, 1, 1] += 0.25
    @test_throws ErrorException PIMC.check_invariants(s)
end
