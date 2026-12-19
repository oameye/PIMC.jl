# MPIEx weak-dependency extension (PIMCMPIExt): missing-extension and uninitialised-MPI
# boundary checks, bit-identical Replicas across 4 MPI ranks on canonical and worm workloads,
# and coupled 4-rank non-reversible parallel tempering against exact finite-M references.
using PathIntegralMonteCarlo, MPI, Test

const WORKER_SCRIPT = raw"""
using PathIntegralMonteCarlo, MPI, Test
using PathIntegralMonteCarlo: check_invariants
include(joinpath(ARGS[1], "test", "helpers", "references.jl"))
include(joinpath(ARGS[1], "test", "helpers", "calibration.jl"))
include(joinpath(ARGS[1], "workloads", "workloads.jl"))

MPI.Init()
comm = MPI.COMM_WORLD
rank = MPI.Comm_rank(comm)
nprocs = MPI.Comm_size(comm)
@assert nprocs == 4
# Every rank checks the gathered observables with `agrees`, so only rank 0 records
# pulls to avoid four identical entries per test set in `test_recorded_pulls`.
rank != 0 && delete!(ENV, "PIMC_TEST_PULLS")

function read_out(f, o)
    hasmethod(f, Tuple{typeof(o)}) || return nothing
    try
        return f(o)
    catch e
        e isa ArgumentError || rethrow()
        return nothing
    end
end

function run_replicas_workload(build, executor; count, steps, seed = 5)
    s, moves, observables = build(; seed)
    r = Replicas(s, moves; count)
    thermalise!(r; steps, executor)
    measure!(r, observables; steps, every = 5, executor)
    return map(o -> (sample_count(o), read_out(estimate, o), read_out(distribution, o), read_out(replica_error, o)), observables)
end

@testset "MPI rank $rank" begin
    @testset "Boundary checks inside MPI" begin
        s1 = System(HarmonicTrap(1.0); N = 2, M = 8, β = 1.0, L = 16.0, seed = 1)
        s2 = System(HarmonicTrap(1.0); N = 2, M = 8, β = 1.5, L = 16.0, seed = 2)
        t2 = Tempering([s1, s2], canonical_moves(s1))
        @test_throws ArgumentError thermalise!(t2; steps = 10, executor = MPIEx(comm))
        obs2 = [(ThermodynamicEnergy(t2[i]),) for i in eachindex(t2)]
        @test_throws ArgumentError measure!(t2, obs2; steps = 10, executor = MPIEx(comm))

        r = Replicas(s1, canonical_moves(s1); count = 2)
        bad_ex = MPIEx(comm; local_executor = MPIEx(comm))
        @test_throws ArgumentError thermalise!(r; steps = 10, executor = bad_ex)
    end

    @testset "Replicas bit-identical to SerialEx" begin
        for name in (:pair_N2_M10, :worm_N4_M16)
            build = WORKLOADS[name]
            for count in (4, 6)
                serial = run_replicas_workload(build, SerialEx(); count, steps = 200)
                mpi_serial = run_replicas_workload(build, MPIEx(comm); count, steps = 200)
                @test isequal(mpi_serial, serial)
            end
        end
        # Hybrid MPI + ThreadedEx per rank
        build = WORKLOADS[:pair_N2_M10]
        serial = run_replicas_workload(build, SerialEx(); count = 8, steps = 200)
        mpi_threaded = run_replicas_workload(build, MPIEx(comm; local_executor = ThreadedEx()); count = 8, steps = 200)
        @test isequal(mpi_threaded, serial)
    end

    # Under Chin the pair interaction enters the total force, so the swap weight of each rank
    # evaluates the forces of the configuration it received from its partner. Four beads, a
    # stiff pair and frequent swaps make the force term large enough that forces read from a
    # stale cache of the received configuration fail the energies and the swap rates.
    @testset "Tempering 4-temperature harmonic-trap ladder, $name" for (name, action, exact_energy) in (
            ("Primitive", Primitive(), (β, M, dim; κ) -> exact_energy_2(β, M, dim; κ, bosons = true)),
            ("Chin", Chin(; α = 0.3), (β, M, dim; κ) -> chin_energy_2(β, M, dim, 0.3; κ, bosons = true)),
        )
        M, dim, κ = 4, 2, 2.0
        βs = [1.0, 1.5, 2.2, 3.2]
        systems = [
            System(HarmonicTrap(1.0), HarmonicInteraction(κ); N = 2, M, β, L = 16.0, dim, action, seed = 200 + i, initial_extent = 2.0)
                for (i, β) in enumerate(βs)
        ]
        moves = [canonical_moves(s) for s in systems]
        t = Tempering(systems, moves)
        ex = MPIEx(comm)
        thermalise!(t; steps = 8_000, swap_every = 5, executor = ex)
        obs = [(; E = ThermodynamicEnergy(s)) for s in systems]
        measure!(t, obs; steps = 50_000, swap_every = 5, every = 10, executor = ex)

        @test check_invariants(t[rank + 1])
        for (i, β) in enumerate(βs)
            exact = exact_energy(β, M, dim; κ)
            @test agrees(estimate(obs[i].E), exact)
        end
        rates = swap_rates(t)
        @test length(rates) == 3
        @test all(>(0.1), rates)
        @test round_trips(t) > 0
        # All ranks hold identical swap_rates and round_trips
        @test rates == MPI.bcast(rates, 0, comm)
        @test round_trips(t) == MPI.bcast(round_trips(t), 0, comm)
    end

    @testset "Tempering 4-point grand-canonical μ ladder" begin
        β, M, dim, cap = 1.0, 8, 2, 14
        μs = [0.2, 0.8, 1.4, 2.0]
        systems = [
            System(HarmonicTrap(1.0); N = 2, M, β, L = 16.0, dim, ensemble = GrandCanonical(μ; capacity = cap), seed = 100 + i)
                for (i, μ) in enumerate(μs)
        ]
        moves = [worm_moves(s) for s in systems]
        t = Tempering(systems, moves)
        ex = MPIEx(comm)
        thermalise!(t; steps = 10_000, swap_every = 50, executor = ex)
        obs = [(; E = ThermodynamicEnergy(s), N = ParticleNumber(s)) for s in systems]
        measure!(t, obs; steps = 60_000, swap_every = 50, every = 10, executor = ex)

        @test check_invariants(t[rank + 1])
        τ = β / M
        z(k) = exp(dim * mode_lnz(periodic(k * M), τ, 1.0))
        ε(k) = dim * k * mode_energy(periodic(k * M), τ, 1.0, k * M)
        Z, E_canon = ideal_boson_ladder(z, ε, cap)
        for (i, μ) in enumerate(μs)
            exact = grand_canonical_moments(Z, E_canon, β, μ; V = 16.0^dim)
            @test agrees(estimate(obs[i].E), exact.energy)
            @test agrees(estimate(obs[i].N), exact.N)
        end
        @test all(>(0.1), swap_rates(t))
        @test round_trips(t) > 0
    end
end

MPI.Finalize()
"""

@testset "Missing extension without MPI" begin
    code = """
    using PathIntegralMonteCarlo, Test
    s = System(HarmonicTrap(1.0); N = 2, M = 8, β = 1.0, L = 16.0, seed = 1)
    m = canonical_moves(s)
    r = Replicas(s, m; count = 2)
    @test_throws ArgumentError thermalise!(r; steps = 10, executor = MPIEx(nothing))
    @test_throws ArgumentError measure!(r, (ThermodynamicEnergy(s),); steps = 10, executor = MPIEx(nothing))
    s2 = System(HarmonicTrap(1.0); N = 2, M = 8, β = 1.5, L = 16.0, seed = 2)
    t = Tempering([s, s2], m)
    @test_throws ArgumentError thermalise!(t; steps = 10, executor = MPIEx(nothing))
    @test_throws ArgumentError measure!(t, [(ThermodynamicEnergy(s),), (ThermodynamicEnergy(s2),)]; steps = 10, executor = MPIEx(nothing))
    """
    cmd = `$(Base.julia_cmd()) --project=$(Base.active_project()) --startup-file=no -e $code`
    @test success(cmd)
end

@testset "Boundary checks before MPI.Init" begin
    @test !MPI.Initialized()
    s1 = System(HarmonicTrap(1.0); N = 2, M = 8, β = 1.0, L = 16.0, seed = 1)
    s2 = System(HarmonicTrap(1.0); N = 2, M = 8, β = 1.5, L = 16.0, seed = 2)
    m = canonical_moves(s1)
    r = Replicas(s1, m; count = 2)
    @test_throws ArgumentError thermalise!(r; steps = 10, executor = MPIEx(MPI.COMM_WORLD))
    @test_throws ArgumentError measure!(r, (ThermodynamicEnergy(s1),); steps = 10, executor = MPIEx(MPI.COMM_WORLD))
    t = Tempering([s1, s2], m)
    @test_throws ArgumentError thermalise!(t; steps = 10, executor = MPIEx(MPI.COMM_WORLD))
    @test_throws ArgumentError measure!(t, [(ThermodynamicEnergy(s1),), (ThermodynamicEnergy(s2),)]; steps = 10, executor = MPIEx(MPI.COMM_WORLD))
end

@testset "MPIEx 4-rank execution" begin
    repo_root = normpath(joinpath(@__DIR__, "..", ".."))
    mktemp() do path, io
        write(io, WORKER_SCRIPT)
        close(io)
        cmd = `$(MPI.mpiexec()) -n 4 $(Base.julia_cmd()) --project=$(Base.active_project()) --startup-file=no $path $repo_root`
        @test success(pipeline(cmd; stdout = stdout, stderr = stderr))
    end
end
