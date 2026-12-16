# Cluster array-job task driver for PathIntegralMonteCarlo.jl.
#
# Runs replica `r` of a canonical trapped-boson simulation, resuming bit-identically from
# `state_<r>.bin` if a previous run was stopped by a wall-time limit or preemption.
#
# Usage:
#   julia --project=examples examples/cluster/array_task.jl [task_id] [outdir]
#
# Environment variables (overridable):
#   SGE_TASK_ID / SLURM_ARRAY_TASK_ID : task index r >= 1 (if not passed as ARGS[1])
#   PIMC_OUTDIR       : output directory (default: "cluster_out")
#   PIMC_SEED         : base seed (default: 1)
#   PIMC_THERM_STEPS  : thermalisation steps (default: 10_000)
#   PIMC_TOTAL_STEPS  : measurement steps per task (default: 200_000)
#   PIMC_CHUNK_STEPS  : checkpoint interval in steps, multiple of every (default: 50_000)
#   PIMC_EVERY        : sampling stride (default: 10)
#   PIMC_WALL_SECONDS : soft wall-time budget in seconds (default: Inf)

using PathIntegralMonteCarlo
using PathIntegralMonteCarlo: replica_seed

function parse_task_id()
    if !isempty(ARGS)
        return parse(Int, ARGS[1])
    elseif haskey(ENV, "SGE_TASK_ID")
        return parse(Int, ENV["SGE_TASK_ID"])
    elseif haskey(ENV, "SLURM_ARRAY_TASK_ID")
        return parse(Int, ENV["SLURM_ARRAY_TASK_ID"])
    else
        error("provide task_id as ARGS[1] or set SGE_TASK_ID / SLURM_ARRAY_TASK_ID")
    end
end

function build_task(r::Int, base_seed::Int)
    seed = replica_seed(base_seed, r)
    s = System(HarmonicTrap(1.0), HarmonicInteraction(0.5); N = 4, M = 16, β = 2.0, L = 20.0, seed)
    moves = canonical_moves(s)
    obs = (E = ThermodynamicEnergy(s), Ev = VirialEnergy(s), cycles = PermutationCycles(s))
    return s, moves, obs
end

function main()
    r = parse_task_id()
    outdir = length(ARGS) >= 2 ? ARGS[2] : get(ENV, "PIMC_OUTDIR", "cluster_out")
    base_seed = parse(Int, get(ENV, "PIMC_SEED", "1"))
    therm_steps = parse(Int, get(ENV, "PIMC_THERM_STEPS", "10000"))
    total_steps = parse(Int, get(ENV, "PIMC_TOTAL_STEPS", "200000"))
    chunk_steps = parse(Int, get(ENV, "PIMC_CHUNK_STEPS", "50000"))
    every = parse(Int, get(ENV, "PIMC_EVERY", "10"))
    wall_seconds = parse(Float64, get(ENV, "PIMC_WALL_SECONDS", "Inf"))

    mkpath(outdir)
    state_path = joinpath(outdir, "state_$(r).bin")
    s, moves, obs = build_task(r, base_seed)

    completed_steps = 0
    if isfile(state_path)
        load_state!(state_path, s, moves, obs)
        completed_steps = sample_count(obs.E) * every
        println("task $r: resumed from $state_path at $completed_steps / $total_steps steps")
    else
        thermalise!(s, moves; steps = therm_steps)
        save_state(state_path, s, moves, obs)
        println("task $r: thermalised ($therm_steps steps), starting measurement")
    end

    done = run_checkpointed!(
        state_path, s, moves, obs;
        total_steps, chunk_steps, every, wall_seconds, completed_steps,
    )

    if done < total_steps
        println("task $r: wall-time guard reached at $done / $total_steps steps; checkpoint saved to $state_path")
    else
        e = estimate(obs.E)
        println("task $r: completed $done steps; E = $(e.mean) ± $(e.error)")
    end
    return nothing
end

main()
