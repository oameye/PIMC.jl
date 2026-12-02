# No runtime dispatch or inference failure on the Monte Carlo path. Every workload is
# analysed through its public entry points: construction, thermalise!, run!, each measurement
# and its estimate.
using PIMC, JET, Test
using PIMC: measure!
include(joinpath(@__DIR__, "..", "..", "workloads", "workloads.jl"))

@testset "inference: $name" for (name, build) in pairs(WORKLOADS)
    s, moves, measurements = build()
    @test_opt target_modules = (PIMC,) build()
    @test_call target_modules = (PIMC,) build()
    @test_opt target_modules = (PIMC,) thermalise!(s, moves, 10)
    @test_call target_modules = (PIMC,) thermalise!(s, moves, 10)
    @test_opt target_modules = (PIMC,) run!(s, moves, 10, measurements)
    @test_call target_modules = (PIMC,) run!(s, moves, 10, measurements)
    for m in measurements
        @test_opt target_modules = (PIMC,) measure!(m, s)
        @test_call target_modules = (PIMC,) measure!(m, s)
        if hasmethod(estimate, Tuple{typeof(m)})
            @test_opt target_modules = (PIMC,) estimate(m)
            @test_call target_modules = (PIMC,) estimate(m)
        end
    end
end
