# No runtime dispatch or inference failure on the Monte Carlo path. Every workload is
# analysed through its public entry points: construction, thermalise!, measure!, each observable
# and its estimate.
using PIMC, JET, Test
using PIMC: Chains, observe!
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

# A batch of chains of every workload that `Chains` takes, run on the CPU threads.
@testset "inference, chains of $name" for (name, build) in pairs(WORKLOADS)
    s, moves, _ = build()
    observables = (ThermodynamicEnergy(s),)
    b = try
        Chains(s, moves, observables; count = 2)
    catch e
        e isa ArgumentError || rethrow()
        nothing
    end
    if b !== nothing
        @test_opt target_modules = (PIMC,) Chains(s, moves, observables; count = 2)
        @test_call target_modules = (PIMC,) Chains(s, moves, observables; count = 2)
        @test_opt target_modules = (PIMC,) thermalise!(b; steps = 10)
        @test_call target_modules = (PIMC,) thermalise!(b; steps = 10)
        @test_opt target_modules = (PIMC,) measure!(b; steps = 10)
        @test_call target_modules = (PIMC,) measure!(b; steps = 10)
        measure!(b; steps = 40, every = 2)
        @test_opt target_modules = (PIMC,) estimate(b, 1)
        @test_call target_modules = (PIMC,) estimate(b, 1)
    end
end
