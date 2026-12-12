# No runtime dispatch or inference failure on the Monte Carlo path. Every workload is
# analysed through its public entry points: construction, thermalise!, measure!, each observable
# and its estimate.
using PIMC, JET, Test
using PIMC: Chains, HostLoop, observe!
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
    r = Replicas(s, moves; count = 2)
    @test_opt target_modules = (PIMC,) Replicas(s, moves; count = 2)
    @test_call target_modules = (PIMC,) Replicas(s, moves; count = 2)
    for executor in (SerialEx(), ThreadedEx())
        @test_opt target_modules = (PIMC,) thermalise!(r; steps = 10, executor)
        @test_call target_modules = (PIMC,) thermalise!(r; steps = 10, executor)
        @test_opt target_modules = (PIMC,) measure!(r, measurements; steps = 10, executor)
        @test_call target_modules = (PIMC,) measure!(r, measurements; steps = 10, executor)
    end
    for m in measurements
        @test_opt target_modules = (PIMC,) sample_count(m)
        @test_call target_modules = (PIMC,) sample_count(m)
        @test_opt target_modules = (PIMC,) observe!(m, s)
        @test_call target_modules = (PIMC,) observe!(m, s)
        if hasmethod(estimate, Tuple{typeof(m)})
            @test_opt target_modules = (PIMC,) estimate(m)
            @test_call target_modules = (PIMC,) estimate(m)
        end
        if hasmethod(replica_error, Tuple{typeof(m)})
            @test_opt target_modules = (PIMC,) replica_error(m)
            @test_call target_modules = (PIMC,) replica_error(m)
        end
        if hasmethod(covariance, Tuple{typeof(m)})
            @test_opt target_modules = (PIMC,) covariance(m; points = 1:2)
            @test_call target_modules = (PIMC,) covariance(m; points = 1:2)
        end
    end
end

# The replicas of every workload that a batch takes, run by KernelEx on the CPU threads.
@testset "inference, KernelEx of $name" for (name, build) in pairs(WORKLOADS)
    s, moves, measurements = build()
    observables = Tuple(measurements)
    ex = KernelEx(HostLoop())
    r = Replicas(s, moves; count = 2, executor = ex)
    batchable = try
        thermalise!(r; steps = 10, executor = ex)
        true
    catch e
        e isa ArgumentError || rethrow()
        false
    end
    if batchable
        @test_opt target_modules = (PIMC,) Chains(r, observables, ex)
        @test_call target_modules = (PIMC,) Chains(r, observables, ex)
        @test_opt target_modules = (PIMC,) thermalise!(r; steps = 10, executor = ex)
        @test_call target_modules = (PIMC,) thermalise!(r; steps = 10, executor = ex)
        @test_opt target_modules = (PIMC,) measure!(r, observables; steps = 10, executor = ex)
        @test_call target_modules = (PIMC,) measure!(r, observables; steps = 10, executor = ex)
    end
end
