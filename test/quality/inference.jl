# No runtime dispatch or inference failure on the Monte Carlo path. Every workload is
# analysed through its public entry points: construction, thermalise!, measure!, each observable
# and its estimate.
using PIMC, JET, Test
using PIMC: observe!
include(joinpath(@__DIR__, "..", "..", "workloads", "workloads.jl"))

@testset "inference: $name" for (name, build) in pairs(WORKLOADS)
    s, moves, measurements = build()
    @test_opt target_modules = (PIMC,) build()
    @test_call target_modules = (PIMC,) build()
    @test_opt target_modules = (PIMC,) thermalise!(s, moves; steps = 10)
    @test_call target_modules = (PIMC,) thermalise!(s, moves; steps = 10)
    @test_opt target_modules = (PIMC,) measure!(s, moves, measurements; steps = 10)
    @test_call target_modules = (PIMC,) measure!(s, moves, measurements; steps = 10)
    target = 1.0e-3
    done = observables -> estimate(first(observables)).error < target
    @test_opt target_modules = (PIMC,) measure!(s, moves, measurements, Until(done; chunk = 10, min_steps = 10); steps = 30)
    @test_call target_modules = (PIMC,) measure!(s, moves, measurements, Until(done; chunk = 10, min_steps = 10); steps = 30)
    for m in measurements
        @test_opt target_modules = (PIMC,) sample_count(m)
        @test_call target_modules = (PIMC,) sample_count(m)
        @test_opt target_modules = (PIMC,) observe!(m, s)
        @test_call target_modules = (PIMC,) observe!(m, s)
        if hasmethod(estimate, Tuple{typeof(m)})
            @test_opt target_modules = (PIMC,) estimate(m)
            @test_call target_modules = (PIMC,) estimate(m)
        end
        if hasmethod(covariance, Tuple{typeof(m)})
            @test_opt target_modules = (PIMC,) covariance(m; points = 1:2)
            @test_call target_modules = (PIMC,) covariance(m; points = 1:2)
        end
    end
end
