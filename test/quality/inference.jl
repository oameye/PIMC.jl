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
    @test_opt target_modules = (PIMC,) Replicas(s, moves; count = 2, offset = 2)
    @test_call target_modules = (PIMC,) Replicas(s, moves; count = 2, offset = 2)
    for executor in (SerialEx(), ThreadedEx())
        @test_opt target_modules = (PIMC,) thermalise!(r; steps = 10, executor)
        @test_call target_modules = (PIMC,) thermalise!(r; steps = 10, executor)
        @test_opt target_modules = (PIMC,) measure!(r, measurements; steps = 10, executor)
        @test_call target_modules = (PIMC,) measure!(r, measurements; steps = 10, executor)
    end
    s2, moves2, measurements2 = build(; seed = 2)
    t = Tempering([s, s2], [moves, moves2])
    @test_opt target_modules = (PIMC,) Tempering([s, s2], [moves, moves2])
    @test_call target_modules = (PIMC,) Tempering([s, s2], [moves, moves2])
    @test_opt target_modules = (PIMC,) swap_rates(t)
    @test_call target_modules = (PIMC,) swap_rates(t)
    @test_opt target_modules = (PIMC,) round_trips(t)
    @test_call target_modules = (PIMC,) round_trips(t)
    for executor in (SerialEx(), ThreadedEx())
        @test_opt target_modules = (PIMC,) thermalise!(t; steps = 10, swap_every = 5, executor)
        @test_call target_modules = (PIMC,) thermalise!(t; steps = 10, swap_every = 5, executor)
        @test_opt target_modules = (PIMC,) measure!(t, [measurements, measurements2]; steps = 10, swap_every = 5, executor)
        @test_call target_modules = (PIMC,) measure!(t, [measurements, measurements2]; steps = 10, swap_every = 5, executor)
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
    buf = IOBuffer()
    @test_opt target_modules = (PIMC,) write_state(buf, s, moves, measurements)
    @test_call target_modules = (PIMC,) write_state(buf, s, moves, measurements)
    seekstart(buf)
    @test_opt target_modules = (PIMC,) read_state!(buf, s, moves, measurements)
    @test_call target_modules = (PIMC,) read_state!(buf, s, moves, measurements)
    seekstart(buf)
    @test_opt target_modules = (PIMC,) read_observables!(buf, measurements)
    @test_call target_modules = (PIMC,) read_observables!(buf, measurements)
    seekstart(buf)
    @test_opt target_modules = (PIMC,) pool_state!(measurements, buf)
    @test_call target_modules = (PIMC,) pool_state!(measurements, buf)
    mktempdir() do dir
        path = joinpath(dir, "checkpoint.bin")
        @test_opt target_modules = (PIMC,) run_checkpointed!(path, s, moves, measurements; total_steps = 20, chunk_steps = 10, every = 5, wall_seconds = 60.0)
        @test_call target_modules = (PIMC,) run_checkpointed!(path, s, moves, measurements; total_steps = 20, chunk_steps = 10, every = 5, wall_seconds = 60.0)
    end
end

@testset "inference: next_allocation" begin
    errs = [0.2, 0.5, 0.1]
    cnts = [2, 2, 2]
    tgts = [0.1, 0.4, 0.2]
    @test_opt target_modules = (PIMC,) next_allocation(errs, cnts)
    @test_call target_modules = (PIMC,) next_allocation(errs, cnts)
    @test_opt target_modules = (PIMC,) next_allocation(errs, cnts, 0.3)
    @test_call target_modules = (PIMC,) next_allocation(errs, cnts, 0.3)
    @test_opt target_modules = (PIMC,) next_allocation(errs, cnts, tgts)
    @test_call target_modules = (PIMC,) next_allocation(errs, cnts, tgts)
end

@testset "inference: ScaledInteraction tempering" begin
    base = HarmonicInteraction(1.5)
    for action in (Primitive(), TakahashiImada())
        systems = [
            System(HarmonicTrap(1.0), ScaledInteraction(base, α); N = 2, M = 6, β = 1.0, L = 16.0, action, seed = i, initial_extent = 2.0)
                for (i, α) in enumerate((0.0, 0.5, 1.0))
        ]
        moves = [canonical_moves(s) for s in systems]
        obs = [(ThermodynamicEnergy(s),) for s in systems]
        t = Tempering(systems, moves)
        @test_opt target_modules = (PIMC,) Tempering(systems, moves)
        @test_call target_modules = (PIMC,) Tempering(systems, moves)
        for executor in (SerialEx(), ThreadedEx())
            @test_opt target_modules = (PIMC,) thermalise!(t; steps = 10, swap_every = 5, executor)
            @test_call target_modules = (PIMC,) thermalise!(t; steps = 10, swap_every = 5, executor)
            @test_opt target_modules = (PIMC,) measure!(t, obs; steps = 10, swap_every = 5, executor)
            @test_call target_modules = (PIMC,) measure!(t, obs; steps = 10, swap_every = 5, executor)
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

@testset "inference, TemperingBatch" begin
    s = System(HarmonicTrap(1.0), HarmonicInteraction(1.0); N = 2, M = 8, β = 1.0, L = 16.0, seed = 1, initial_extent = 2.0)
    moves = canonical_moves(s)
    betas = [0.8, 1.2]
    ex = KernelEx(HostLoop())
    tb = TemperingBatch(s, moves, betas; ladders = 2, executor = ex)
    obs = [(ThermodynamicEnergy(s), VirialEnergy(s)) for _ in eachindex(betas)]
    @test_opt target_modules = (PIMC,) TemperingBatch(s, moves, betas; ladders = 2, executor = ex)
    @test_call target_modules = (PIMC,) TemperingBatch(s, moves, betas; ladders = 2, executor = ex)
    @test_opt target_modules = (PIMC,) thermalise!(tb; steps = 10, swap_every = 5, executor = ex)
    @test_call target_modules = (PIMC,) thermalise!(tb; steps = 10, swap_every = 5, executor = ex)
    @test_opt target_modules = (PIMC,) measure!(tb, obs; steps = 10, every = 5, swap_every = 5, executor = ex)
    @test_call target_modules = (PIMC,) measure!(tb, obs; steps = 10, every = 5, swap_every = 5, executor = ex)
    @test_opt target_modules = (PIMC,) swap_rates(tb)
    @test_call target_modules = (PIMC,) swap_rates(tb)
    @test_opt target_modules = (PIMC,) round_trips(tb)
    @test_call target_modules = (PIMC,) round_trips(tb)
end

@testset "inference: MultiTryDisplace" begin
    for cache_pairs in (false, true)
        s = System(HarmonicTrap(1.0), HarmonicInteraction(1.0); N = 2, M = 8, β = 1.0, L = 16.0, seed = 1, initial_extent = 2.0, cache_pairs)
        moves = (MultiTryDisplace(1.0; trials = 4), Reshape(4), Permute(4))
        obs = (ThermodynamicEnergy(s),)
        @test_opt target_modules = (PIMC,) thermalise!(s, moves; steps = 10)
        @test_call target_modules = (PIMC,) thermalise!(s, moves; steps = 10)
        @test_opt target_modules = (PIMC,) measure!(s, moves, obs; steps = 10)
        @test_call target_modules = (PIMC,) measure!(s, moves, obs; steps = 10)
        ex = KernelEx(HostLoop())
        r = Replicas(s, moves; count = 2, executor = ex)
        @test_opt target_modules = (PIMC,) thermalise!(r; steps = 10, executor = ex)
        @test_call target_modules = (PIMC,) thermalise!(r; steps = 10, executor = ex)
        @test_opt target_modules = (PIMC,) measure!(r, obs; steps = 10, executor = ex)
        @test_call target_modules = (PIMC,) measure!(r, obs; steps = 10, executor = ex)
        buf = IOBuffer()
        @test_opt target_modules = (PIMC,) write_state(buf, s, moves, obs)
        @test_call target_modules = (PIMC,) write_state(buf, s, moves, obs)
        seekstart(buf)
        @test_opt target_modules = (PIMC,) read_state!(buf, s, moves, obs)
        @test_call target_modules = (PIMC,) read_state!(buf, s, moves, obs)
    end
end

@testset "inference: EventChainDisplace" begin
    for cache_pairs in (false, true)
        s = System(NoPotential(), HarmonicInteraction(1.0); dim = 2, N = 2, M = 4, β = 1.0, L = 8.0, seed = 1, cache_pairs)
        moves = (EventChainDisplace(2.0), Reshape(2), Permute(2))
        obs = (ThermodynamicEnergy(s),)
        @test_opt target_modules = (PIMC,) thermalise!(s, moves; steps = 10)
        @test_call target_modules = (PIMC,) thermalise!(s, moves; steps = 10)
        @test_opt target_modules = (PIMC,) measure!(s, moves, obs; steps = 10)
        @test_call target_modules = (PIMC,) measure!(s, moves, obs; steps = 10)
        ex = KernelEx(HostLoop())
        r = Replicas(s, moves; count = 2, executor = ex)
        @test_opt target_modules = (PIMC,) thermalise!(r; steps = 10, executor = ex)
        @test_call target_modules = (PIMC,) thermalise!(r; steps = 10, executor = ex)
        @test_opt target_modules = (PIMC,) measure!(r, obs; steps = 10, executor = ex)
        @test_call target_modules = (PIMC,) measure!(r, obs; steps = 10, executor = ex)
        buf = IOBuffer()
        @test_opt target_modules = (PIMC,) write_state(buf, s, moves, obs)
        @test_call target_modules = (PIMC,) write_state(buf, s, moves, obs)
        seekstart(buf)
        @test_opt target_modules = (PIMC,) read_state!(buf, s, moves, obs)
        @test_call target_modules = (PIMC,) read_state!(buf, s, moves, obs)
    end
end
