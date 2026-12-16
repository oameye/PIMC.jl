# Cluster array runs with checkpoint/resume and offline merging, plus adaptive replica
# allocation over a multi-temperature harmonic-trap scan.
using PathIntegralMonteCarlo, Test
using PathIntegralMonteCarlo: pool!, replica_seed
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))

@testset "16-task cluster array with 25% mid-run kills matches uninterrupted 16-replica run bit-for-bit" begin
    β, M, κ = 1.0, 10, 0.5
    base_seed = 42
    therm_steps = 2_000
    total_steps = 10_000
    every = 10
    ntasks = 16
    killed = Set((4, 8, 12, 16))

    build_setup(seed) = begin
        s = System(HarmonicTrap(1.0), HarmonicInteraction(κ); N = 2, M, β, L = 16.0, seed, initial_extent = 2.0)
        moves = (Displace(1.0), Reshape(5), Permute(5))
        obs = (E = ThermodynamicEnergy(s), Ev = VirialEnergy(s), cycles = PermutationCycles(s))
        (s, moves, obs)
    end

    # Reference: uninterrupted 16-replica run with the same per-task seeds, pooled in memory.
    _, _, obs_ref = build_setup(base_seed)
    for task_id in 1:ntasks
        s, moves, obs = build_setup(replica_seed(base_seed, task_id))
        thermalise!(s, moves; steps = therm_steps)
        measure!(s, moves, obs; steps = total_steps, every)
        pool!(obs_ref, obs)
    end

    # Simulated 16-task cluster array where 25% of tasks stop mid-run, save, reload, and finish.
    mktempdir() do dir
        for task_id in 1:ntasks
            path = joinpath(dir, "state_$(task_id).bin")
            seed = replica_seed(base_seed, task_id)
            s, moves, obs = build_setup(seed)
            thermalise!(s, moves; steps = therm_steps)

            if task_id in killed
                half = total_steps ÷ 2
                done1 = run_checkpointed!(path, s, moves, obs; total_steps = half, chunk_steps = 2_500, every)
                @test done1 == half

                # Simulate fresh cluster task process resuming from the atomic checkpoint.
                s2, moves2, obs2 = build_setup(seed)
                load_state!(path, s2, moves2, obs2)
                done2 = run_checkpointed!(path, s2, moves2, obs2; total_steps, chunk_steps = 2_500, every, completed_steps = done1)
                @test done2 == total_steps
            else
                done = run_checkpointed!(path, s, moves, obs; total_steps, chunk_steps = 5_000, every)
                @test done == total_steps
            end
        end

        # Offline merge via pool_state! without constructing per-task Systems or moves.
        _, _, obs_merged = build_setup(base_seed)
        for task_id in 1:ntasks
            pool_state!(obs_merged, joinpath(dir, "state_$(task_id).bin"))
        end

        for (a, b) in zip(obs_ref, obs_merged)
            @test isequal(estimate(a), estimate(b))
            @test sample_count(a) == sample_count(b) == ntasks * (total_steps ÷ every)
            @test replica_error(a) === replica_error(b)
        end
    end
end

@testset "run_checkpointed! wall-time guard and bit-identical resume" begin
    s_ref = System(HarmonicTrap(1.0); N = 2, M = 8, β = 1.0, L = 16.0, seed = 13)
    moves_ref = canonical_moves(s_ref)
    obs_ref = (E = ThermodynamicEnergy(s_ref), Ev = VirialEnergy(s_ref))
    thermalise!(s_ref, moves_ref; steps = 1_000)
    measure!(s_ref, moves_ref, obs_ref; steps = 4_000, every = 10)

    mktempdir() do dir
        path = joinpath(dir, "wall.bin")
        s1 = System(HarmonicTrap(1.0); N = 2, M = 8, β = 1.0, L = 16.0, seed = 13)
        moves1 = canonical_moves(s1)
        obs1 = (E = ThermodynamicEnergy(s1), Ev = VirialEnergy(s1))
        thermalise!(s1, moves1; steps = 1_000)

        # Tiny wall budget forces clean exit after the first chunk.
        done1 = run_checkpointed!(path, s1, moves1, obs1; total_steps = 4_000, chunk_steps = 1_000, every = 10, wall_seconds = 1.0e-9)
        @test done1 == 1_000
        @test isfile(path)

        # Resume in a fresh system and finish the remaining steps.
        s2 = System(HarmonicTrap(1.0); N = 2, M = 8, β = 1.0, L = 16.0, seed = 999)
        moves2 = canonical_moves(s2)
        obs2 = (E = ThermodynamicEnergy(s2), Ev = VirialEnergy(s2))
        load_state!(path, s2, moves2, obs2)
        done2 = run_checkpointed!(path, s2, moves2, obs2; total_steps = 4_000, chunk_steps = 1_000, every = 10, completed_steps = done1)
        @test done2 == 4_000

        for (a, b) in zip(obs_ref, obs2)
            @test isequal(estimate(a), estimate(b))
            @test sample_count(a) == sample_count(b)
        end
    end
end

@testset "Replicas offset matches contiguous replica streams bit-for-bit" begin
    s = System(HarmonicTrap(1.0); N = 2, M = 8, β = 1.0, L = 16.0, seed = 5)
    moves = canonical_moves(s)

    obs_full = (E = ThermodynamicEnergy(s),)
    r_full = Replicas(s, moves; count = 4)
    thermalise!(r_full; steps = 1_000)
    measure!(r_full, obs_full; steps = 5_000, every = 10)

    obs_split = (E = ThermodynamicEnergy(s),)
    for off in (0, 2)
        r_batch = Replicas(s, moves; count = 2, offset = off)
        thermalise!(r_batch; steps = 1_000)
        measure!(r_batch, obs_split; steps = 5_000, every = 10)
    end

    @test isequal(estimate(obs_full.E), estimate(obs_split.E))
    @test replica_error(obs_full.E) === replica_error(obs_split.E)
    @test sample_count(obs_full.E) == sample_count(obs_split.E)
end

@testset "Adaptive allocation over 5-point harmonic-trap temperature scan" begin
    betas = [0.25, 0.5, 1.0, 2.0, 4.0]
    Ms = [max(8, round(Int, 8 * β)) for β in betas]
    npts = length(betas)
    target_error = 0.25
    pilot = 2
    batch_size = 2
    max_replicas = 120
    therm_steps = 2_000
    meas_steps = 20_000
    every = 10

    templates = [
        let s = System(HarmonicTrap(1.0); N = 2, M = Ms[k], β = betas[k], L = 20.0, seed = 100 + k)
            moves = canonical_moves(s)
            obs = (E = ThermodynamicEnergy(s),)
            (s, moves, obs)
        end for k in 1:npts
    ]

    counts = zeros(Int, npts)
    errors = fill(NaN, npts)

    function run_batch!(k::Int, nrep::Int)
        s, moves, obs = templates[k]
        r = Replicas(s, moves; count = nrep, offset = counts[k])
        thermalise!(r; steps = therm_steps)
        measure!(r, obs; steps = meas_steps, every)
        counts[k] += nrep
        e = estimate(obs.E)
        errors[k] = counts[k] >= 2 ? max(e.error, replica_error(obs.E)) : e.error
        return nothing
    end

    # Pilot batch at every grid point.
    for k in 1:npts
        run_batch!(k, pilot)
    end

    # Adaptive independent replica batches until every point meets target_error.
    while sum(counts) + batch_size <= max_replicas
        k = next_allocation(errors, counts, target_error; min_replicas = pilot)
        k == 0 && break
        run_batch!(k, batch_size)
    end

    # Every point meets the target error and agrees with exact finite-M energy (no bias).
    for k in 1:npts
        exact = exact_energy_2bosons(betas[k], Ms[k], 2)
        e = estimate(templates[k][3].E)
        @test errors[k] <= target_error
        @test agrees(e, exact)
    end

    # Adaptive allocation uses <= 50% of the replicas/steps of uniform allocation to reach
    # the same worst-case error across all 5 points.
    total_adaptive = sum(counts)
    uniform_equivalent = maximum(counts) * npts
    @test total_adaptive <= 0.5 * uniform_equivalent
end

@testset "next_allocation selection logic and boundary checks" begin
    # Pilot phase: selects fewest replicas first, breaking ties by lowest index.
    @test next_allocation([0.1, 0.9, 0.5], [2, 1, 1]; min_replicas = 2) == 2
    @test next_allocation([0.1, 0.9, 0.5], [0, 1, 2]; min_replicas = 2) == 1

    # Non-finite error prioritized after pilot phase.
    @test next_allocation([0.2, NaN, 0.9], [2, 3, 2]) == 2
    @test next_allocation([0.2, Inf, NaN], [2, 4, 2]) == 3

    # Plain largest error.
    @test next_allocation([0.2, 0.5, 0.3], [2, 2, 2]) == 2
    @test next_allocation([0.5, 0.5, 0.1], [2, 2, 2]) == 1

    # Scalar target: 0 when all met, else largest error above target.
    @test next_allocation([0.1, 0.2, 0.15], [2, 2, 2], 0.2) == 0
    @test next_allocation([0.1, 0.25, 0.15], [2, 2, 2], 0.2) == 2

    # Per-point targets: maximizes error / target.
    @test next_allocation([0.15, 0.3, 0.1], [2, 2, 2], [0.05, 0.2, 0.1]) == 1
    @test next_allocation([0.05, 0.2, 0.1], [2, 2, 2], [0.05, 0.2, 0.1]) == 0

    # ArgumentError boundary checks for next_allocation.
    @test_throws ArgumentError next_allocation(Float64[], Int[])
    @test_throws ArgumentError next_allocation([0.1, 0.2], [2])
    @test_throws ArgumentError next_allocation([0.1, 0.2], [2, 2]; min_replicas = 0)
    @test_throws ArgumentError next_allocation([0.1, 0.2], [-1, 2])
    @test_throws ArgumentError next_allocation([-0.1, 0.2], [2, 2])
    @test_throws ArgumentError next_allocation([0.1, 0.2], [2, 2], 0.0)
    @test_throws ArgumentError next_allocation([0.1, 0.2], [2, 2], -0.1)
    @test_throws ArgumentError next_allocation([0.1, 0.2], [2, 2], Inf)
    @test_throws ArgumentError next_allocation([0.1, 0.2], [2, 2], NaN)
    @test_throws ArgumentError next_allocation([0.1, 0.2], [2, 2], [0.1])
    @test_throws ArgumentError next_allocation([0.1, 0.2], [2, 2], [0.1, 0.0])

    # ArgumentError boundary checks for Replicas offset and run_checkpointed!.
    s = System(HarmonicTrap(1.0); N = 2, M = 8, β = 1.0, L = 16.0, seed = 1)
    moves = canonical_moves(s)
    obs = (E = ThermodynamicEnergy(s),)
    @test_throws ArgumentError Replicas(s, moves; count = 2, offset = -1)
    mktempdir() do dir
        path = joinpath(dir, "bad.bin")
        @test_throws ArgumentError run_checkpointed!(path, s, moves, obs; total_steps = -1, chunk_steps = 10, every = 10)
        @test_throws ArgumentError run_checkpointed!(path, s, moves, obs; total_steps = 100, chunk_steps = 10, every = 10, completed_steps = -1)
        @test_throws ArgumentError run_checkpointed!(path, s, moves, obs; total_steps = 100, chunk_steps = 0, every = 10)
        @test_throws ArgumentError run_checkpointed!(path, s, moves, obs; total_steps = 100, chunk_steps = 10, every = 0)
        @test_throws ArgumentError run_checkpointed!(path, s, moves, obs; total_steps = 100, chunk_steps = 15, every = 10)
        @test_throws ArgumentError run_checkpointed!(path, s, moves, obs; total_steps = 100, chunk_steps = 10, every = 10, wall_seconds = 0.0)
        @test_throws ArgumentError run_checkpointed!(path, s, moves, obs; total_steps = 100, chunk_steps = 10, every = 10, wall_seconds = -1.0)
        @test_throws ArgumentError run_checkpointed!(path, s, moves, obs; total_steps = 100, chunk_steps = 10, every = 10, wall_seconds = NaN)
    end
end
