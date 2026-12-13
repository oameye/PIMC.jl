# Shared plumbing of the thesis reproduction scripts (`thesis_*.jl`): the task list of a
# script, the one-row result files its cluster tasks write, and their collection into the
# committed data in `thesis_data/`.
#
# A script lists its tasks (one chain or one parameter point each). Run plainly it does all of
# them in turn; as a task of an SGE array job (`qsub -t 1-N`, see `cluster/thesis_array.sh`)
# it does the one that `SGE_TASK_ID` selects. Each task writes one file under `RUNS`
# (`THESIS_RUNS`, `thesis_runs/` by default); `collect_rows` joins them into `thesis_data/`.
using DelimitedFiles

const DATA = joinpath(@__DIR__, "thesis_data")
const RUNS = get(ENV, "THESIS_RUNS", joinpath(@__DIR__, "thesis_runs"))

"""`(index, task)` pairs this process runs: all of `tasks`, or the one `SGE_TASK_ID` selects."""
function my_tasks(tasks)
    id = get(ENV, "SGE_TASK_ID", "undefined")
    id == "undefined" && return collect(enumerate(tasks))
    k = parse(Int, id)
    return [(k, tasks[k])]
end

"""Write `name_k.csv` under `RUNS` with the one row `values` under the column names `header`."""
function save_row(name, k, header, values)
    mkpath(RUNS)
    open(joinpath(RUNS, "$(name)_$k.csv"), "w") do io
        println(io, join(header, ","))
        println(io, join(values, ","))
    end
    return nothing
end

"""
Join the rows `name_k.csv` of `RUNS` in task order into `thesis_data/name.csv` and return
the header, the rows as vectors of strings and the task indices.
"""
function collect_rows(name)
    files = filter(f -> occursin(Regex("^$(name)_[0-9]+\\.csv\$"), f), readdir(RUNS))
    sort!(files; by = f -> parse(Int, match(r"_([0-9]+)\.csv$", f).captures[1]))
    isempty(files) && error("no rows $(name)_*.csv in $RUNS")
    lines = [readlines(joinpath(RUNS, f)) for f in files]
    mkpath(DATA)
    open(joinpath(DATA, "$name.csv"), "w") do io
        println(io, lines[1][1])
        foreach(l -> println(io, l[2]), lines)
    end
    indices = [parse(Int, match(r"_([0-9]+)\.csv$", f).captures[1]) for f in files]
    return split(lines[1][1], ','), [split(l[2], ',') for l in lines], indices
end

"""`true` when the script was started with the argument `collect`: only join the rows."""
collect_only() = "collect" in ARGS

"""Mean and standard error of the mean of the values `x`, for the spread between seeds."""
function seed_mean(x)
    n = length(x)
    m = sum(x) / n
    return m, n > 1 ? sqrt(sum(abs2, x .- m) / (n * (n - 1))) : NaN
end

"""Round to `digits` significant digits for the result files."""
sig(x; digits = 6) = x isa AbstractFloat && isfinite(x) ? round(x; sigdigits = digits) : x
