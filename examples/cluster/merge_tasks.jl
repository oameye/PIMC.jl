# Offline merger for cluster array-job state files.
#
# Pools `state_<r>.bin` files in ascending integer task order via `pool_state!` without
# constructing a `System` or moves for each file, then reports pooled `estimate` and
# between-replica `replica_error`.
#
# Usage:
#   julia --project=examples examples/cluster/merge_tasks.jl [outdir]

using PathIntegralMonteCarlo

function task_files(outdir::AbstractString)
    entries = Tuple{Int, String}[]
    for name in readdir(outdir)
        m = match(r"^state_(\d+)\.bin$", name)
        m === nothing && continue
        push!(entries, (parse(Int, m.captures[1]), joinpath(outdir, name)))
    end
    sort!(entries; by = first)
    return entries
end

function main()
    outdir = isempty(ARGS) ? get(ENV, "PIMC_OUTDIR", "cluster_out") : ARGS[1]
    files = task_files(outdir)
    isempty(files) && error("no state_<r>.bin files found in $outdir")

    # Template system matching array_task.jl to allocate empty observables.
    s = System(HarmonicTrap(1.0), HarmonicInteraction(0.5); N = 4, M = 16, β = 2.0, L = 20.0, seed = 1)
    obs = (E = ThermodynamicEnergy(s), Ev = VirialEnergy(s), cycles = PermutationCycles(s))

    for (_, path) in files
        pool_state!(obs, path)
    end

    println("Merged $(length(files)) task files from $outdir")
    for (name, o) in pairs(obs)
        e = estimate(o)
        rerr = length(files) >= 2 ? replica_error(o) : NaN
        println("  $name: $(e.mean) ± $(e.error) (blocked), replica_error = $rerr, samples = $(sample_count(o))")
    end
    return nothing
end

main()
