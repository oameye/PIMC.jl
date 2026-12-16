# DistributedEx: replicas on worker processes give the results of SerialEx to the bit, whatever
# the number of workers, also when a worker exits during a call; and a call checks its
# workers where it enters.
using PathIntegralMonteCarlo, Test
using Distributed: Distributed, addprocs, rmprocs, nprocs, workers, remotecall_fetch, remotecall, @everywhere
include(joinpath(@__DIR__, "..", "..", "workloads", "workloads.jl"))

# The read-out of `o`, or nothing when it refuses for want of samples in the sector it needs.
function read_out(f, o)
    hasmethod(f, Tuple{typeof(o)}) || return nothing
    try
        return f(o)
    catch e
        e isa ArgumentError || rethrow()
        return nothing
    end
end

# Thermalised and measured replicas of a workload on `executor`: what every observable reads out.
function run_workload(build, executor; count, steps, seed = 5)
    s, moves, observables = build(; seed)
    r = Replicas(s, moves; count)
    thermalise!(r; steps, executor)
    measure!(r, observables; steps, every = 5, executor)
    return map(o -> (sample_count(o), read_out(estimate, o), read_out(distribution, o), read_out(replica_error, o)), observables)
end

@testset "A call without workers" begin
    s, moves, observables = WORKLOADS[:pair_N2_M10](; seed = 1)
    r = Replicas(s, moves; count = 2)
    @test_throws ArgumentError thermalise!(r; steps = 10, executor = DistributedEx())
    @test_throws ArgumentError measure!(r, observables; steps = 10, executor = DistributedEx())
    @test_throws ArgumentError thermalise!(r; steps = 10, executor = DistributedEx(; workers = [1]))
end

@testset "Workers" begin
    pids = addprocs(2; exeflags = ["--project=$(Base.active_project())", "-t1", "-O1"])
    try
        # workers without PIMC are refused at the call
        s, moves, observables = WORKLOADS[:pair_N2_M10](; seed = 1)
        r = Replicas(s, moves; count = 2)
        @test_throws ArgumentError thermalise!(r; steps = 10, executor = DistributedEx())
        @everywhere using PathIntegralMonteCarlo

        @testset "Arguments are checked where they enter" begin
            @test_throws ArgumentError thermalise!(r; steps = -1, executor = DistributedEx())
            @test_throws ArgumentError measure!(r, observables; steps = 10, every = 0, executor = DistributedEx())
            @test_throws ArgumentError thermalise!(r; steps = 10, executor = DistributedEx(; workers = [pids[1], pids[1]]))
            @test_throws ArgumentError thermalise!(r; steps = 10, executor = DistributedEx(; workers = [maximum(pids) + 1]))
            @test_throws ArgumentError thermalise!(r; steps = 10, executor = DistributedEx(; workers = [1]))
            g = System(NoPotential(); N = 0, M = 8, β = 1.0, L = 4.0, dim = 1, ensemble = GrandCanonical(-1.0; capacity = 3), seed = 2)
            @test_throws ArgumentError thermalise!(Replicas(g, (Displace(1.0),); count = 2); steps = 10, executor = DistributedEx())
        end

        # canonical, worm with the G-sector estimators, and grand canonical with the ratios
        @testset "Bit identity with SerialEx: $name" for name in (:pair_N2_M10, :worm_N4_M16, :grand_canonical_N2_M10)
            build = WORKLOADS[name]
            serial = run_workload(build, SerialEx(); count = 3, steps = 2_000)
            @test isequal(run_workload(build, DistributedEx(); count = 3, steps = 2_000), serial)
            @test isequal(run_workload(build, DistributedEx(; workers = pids[1:1]); count = 3, steps = 2_000), serial)
        end

        @testset "The replicas are sent and come back" begin
            s, moves, observables = WORKLOADS[:pair_N2_M10](; seed = 9)
            r = Replicas(s, moves; count = 3)
            before = copy(positions(r.systems[1]))
            thermalise!(r; steps = 500, executor = DistributedEx())
            @test positions(r.systems[1]) != before
            # a second call continues the chain, as for one system
            twice = Replicas(s, moves; count = 3)
            thermalise!(twice; steps = 250, executor = SerialEx())
            thermalise!(twice; steps = 250, executor = DistributedEx())
            @test positions(twice.systems[2]) == positions(r.systems[2])
        end

        @testset "A worker that exits during a call" begin
            build = WORKLOADS[:pair_N2_M10]
            serial = run_workload(build, SerialEx(); count = 4, steps = 400_000)
            killer = @async (sleep(0.2); remotecall(exit, pids[1]))
            result = run_workload(build, DistributedEx(); count = 4, steps = 400_000)
            wait(killer)
            @test isequal(result, serial)
            @test !(pids[1] in workers())
        end
    finally
        rmprocs(workers(); waitfor = 30)
        @test nprocs() == 1
    end
end
