# Figure "energy_histogram_better" of arXiv:2406.03959 (Ch. 5): the distribution of the
# thermodynamic energy estimator of one free worldline of J = 100 beads (T = 1, d = 2, λ = 1/2,
# box of side 8 with periodic boundaries) under three move sets: the reshape update alone, open
# and close, and open and close with advance and recede. In the thesis the third distribution was
# skewed to negative energies; the three must coincide. The estimator of a closed configuration,
# E = dN/2τ - Σ|Δr|²/(4λτ²J) over the links, is read from `positions` in the Z sector every
# `EVERY` steps. The exact mean for a free ring of J beads is d/(2β). Each move set runs over
# `SEEDS` (12) independent seeds: the histogram is their average and the error of the mean their
# standard error.
# Run: julia --project=examples examples/thesis_energy_histogram.jl [collect]
using PIMC
include("thesis_common.jl")

const J, β, D, λ, L = 100, 1.0, 2, 0.5, 8.0
const τ = β / J
const SAMPLES = 10^6
const EVERY = 20
const THERMALISATION = 10^5
const EDGES = -40.0:1.0:40.0
const SEEDS = 1:12
const SETS = (
    ("reshape", s -> (Displace(1.0), Reshape(25))),
    ("OC", s -> (Displace(1.0), Reshape(25), OpenClose(J - 1))),
    ("OC+AR", s -> (Displace(1.0), Reshape(25), OpenClose(J - 1), AdvanceRecede(25))),
)
const TASKS = [(; set, seed) for set in 1:3 for seed in SEEDS]
const HEADER = "moves,seed,samples,mean,exact_mean,bin_low,bin_high,frequency"

wrap(x) = x - L * round(x / L)

function thermodynamic_energy(s)
    r = positions(s)
    sum_sq = 0.0
    for j in 1:J
        j′ = j == J ? 1 : j + 1      # one particle: the last bead links to the first
        for c in 1:D
            sum_sq += wrap(r[c, j′, 1] - r[c, j, 1])^2
        end
    end
    return D / (2τ) - sum_sq / (4λ * τ^2 * J)
end

function run_task(k, (; set, seed))
    name, build = SETS[set]
    s = System(NoPotential(); N = 1, M = J, β, L, dim = D, λ, seed = 6000 + 10 * set + seed)
    moves = build(s)
    thermalise!(s, moves; steps = THERMALISATION)
    counts, total, sum_e = zeros(Int, length(EDGES) - 1), 0, 0.0
    for _ in 1:SAMPLES
        measure!(s, moves, (); steps = EVERY)
        sector(s) == Sector.Z || continue
        e = thermodynamic_energy(s)
        total += 1
        sum_e += e
        bin = searchsortedlast(EDGES, e)
        1 <= bin < length(EDGES) && (counts[bin] += 1)
    end
    mkpath(RUNS)
    open(joinpath(RUNS, "energy_histogram_$k.csv"), "w") do io
        println(io, HEADER)
        for b in eachindex(counts)
            println(io, join(map(sig, (name, seed, total, sum_e / total, D / (2β), EDGES[b], EDGES[b + 1], counts[b] / total)), ","))
        end
    end
    return nothing
end

# the histogram of a move set is the average over its seeds; the means per seed stay in
# `energy_histogram_means.csv` for the error of the mean
function collect_histogram()
    files = sort(filter(f -> occursin(r"^energy_histogram_\d+\.csv$", f), readdir(RUNS)); by = f -> parse(Int, match(r"_(\d+)\.csv", f).captures[1]))
    mkpath(DATA)
    tables = [readdlm(joinpath(RUNS, f), ',', Any; header = true)[1] for f in files]
    open(joinpath(DATA, "energy_histogram_means.csv"), "w") do io
        println(io, "moves,seed,samples,mean,exact_mean")
        foreach(t -> println(io, join(t[1, 1:5], ",")), tables)
    end
    open(joinpath(DATA, "energy_histogram.csv"), "w") do io
        println(io, "moves,bin_low,bin_high,frequency")
        for (name, _) in SETS
            members = [t for t in tables if t[1, 1] == name]
            for b in axes(members[1], 1)
                println(io, join((name, members[1][b, 6], members[1][b, 7], sig(sum(t[b, 8] for t in members) / length(members))), ","))
            end
        end
    end
    return nothing
end

collect_only() || foreach(((k, t),) -> run_task(k, t), my_tasks(TASKS))
(collect_only() || get(ENV, "SGE_TASK_ID", "undefined") == "undefined") && collect_histogram()
