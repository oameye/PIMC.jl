# Table "accaptance ratios" of arXiv:2406.03959 (Ch. 5): acceptance of the Markov-chain moves
# for N = 5 ideal bosons in the two-dimensional unit trap at T = 1 with J = 100 beads (thesis:
# centre of mass 0.637, reshape 0.740, permutation 0.340). The package tunes the size of every
# move during thermalisation towards its own target rate and freezes it for the measurement;
# the rates here are those of the measured steps, for the canonical and the worm move set,
# over independent seeds.
# Run: julia --project=examples examples/thesis_acceptance_ratios.jl [collect]
using PIMC
include("thesis_common.jl")

const N, M, β = 5, 100, 1.0
const SEEDS = 1:8
const THERMALISATION = 10^6
const STEPS = 10^7
const SETS = (("canonical", canonical_moves), ("worm", worm_moves))
const TASKS = [(; name, build, seed) for (name, build) in SETS for seed in SEEDS]
const HEADER = ["moves", "seed", "move", "size", "acceptance"]

function run_task(k, (; name, build, seed))
    s = System(HarmonicTrap(1.0); N, M, β, L = 100.0, dim = 2, λ = 0.5, seed = 3000 + seed)
    moves = build(s)
    thermalise!(s, moves; steps = THERMALISATION)
    before = map(m -> (attempts(m), acceptance_rate(m)), moves)
    measure!(s, moves, (); steps = STEPS)
    mkpath(RUNS)
    open(joinpath(RUNS, "acceptance_ratios_$k.csv"), "w") do io
        println(io, join(HEADER, ","))
        for (m, (n₀, r₀)) in zip(moves, before)
            n = attempts(m) - n₀
            accepted = acceptance_rate(m) * attempts(m) - r₀ * n₀
            println(io, join(map(sig, (name, seed, nameof(typeof(m)), move_size(m), n == 0 ? NaN : accepted / n)), ","))
        end
    end
    return nothing
end

# the file of a task holds one row per move: join them all
function collect_acceptance()
    files = sort(filter(f -> occursin(r"^acceptance_ratios_\d+\.csv$", f), readdir(RUNS)); by = f -> parse(Int, match(r"_(\d+)\.csv", f).captures[1]))
    mkpath(DATA)
    open(joinpath(DATA, "acceptance_ratios.csv"), "w") do io
        println(io, join(HEADER, ","))
        for f in files
            foreach(l -> println(io, l), readlines(joinpath(RUNS, f))[2:end])
        end
    end
    return nothing
end

collect_only() || foreach(((k, t),) -> run_task(k, t), my_tasks(TASKS))
(collect_only() || get(ENV, "SGE_TASK_ID", "undefined") == "undefined") && collect_acceptance()
