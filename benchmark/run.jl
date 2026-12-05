# Run the suite with its Efficiency group, print the minimum time, memory and allocations of
# every benchmark, and save the minimum estimates. Without an argument the results go to
# benchmark/results/ under the time and commit of the run, and the table also shows the ratio
# to the previous saved run, so local changes are compared run to run. With an output path
# (the benchmark tracker) only that file is written, as the custom format of
# github-action-benchmark: the time of each benchmark with the CPU model of the machine in its
# extra field, so that a step on the dashboard can be told from a change of runner.
# Usage: julia --project=benchmark benchmark/run.jl [output.json]
using BenchmarkTools: BenchmarkTools, allocs, gctime, leaves, memory, prettymemory, prettytime, ratio, tune!
using Dates: format, now
using JSON: JSON

include(joinpath(@__DIR__, "benchmarks.jl"))
include(joinpath(@__DIR__, "efficiency.jl"))
benchmark_efficiency!(SUITE)

const RESULTS = joinpath(@__DIR__, "results")

function previous_result()
    isdir(RESULTS) || return nothing
    files = sort(filter(f -> occursin(r"^\d{4}-\d{2}-\d{2}_\d{6}_.*\.json$", basename(f)), readdir(RESULTS; join = true)))
    return isempty(files) ? nothing : (basename(last(files)), only(BenchmarkTools.load(last(files))))
end

# The estimate at `path` in a saved group, or nothing when the benchmark is new.
function lookup(group, path)
    for key in path
        haskey(group, key) || return nothing
        group = group[key]
    end
    return group
end

function report(estimates, previous)
    isnothing(previous) || println("ratio to ", first(previous))
    for (path, est) in sort(collect(leaves(estimates)); by = first)
        line = rpad(join(path, " / "), 60) * lpad(prettytime(BenchmarkTools.time(est)), 12) *
            lpad(prettymemory(memory(est)), 12) * lpad(string(allocs(est)), 8) * " allocs"
        old = isnothing(previous) ? nothing : lookup(last(previous), path)
        if !isnothing(old)
            line *= lpad(string(round(BenchmarkTools.time(ratio(est, old)); digits = 2)), 8)
        end
        println(line)
    end
    return nothing
end

# The entries of the benchmark history: name category/scenario/parameter, the minimum time in
# ns, and the memory, allocations and CPU model of the run.
function history_entries(estimates)
    cpu = Sys.cpu_info()[1].model
    return map(sort(collect(leaves(estimates)); by = first)) do (path, est)
        extra = "gctime=$(gctime(est))\nmemory=$(memory(est))\nallocs=$(allocs(est))\ncpu=$cpu"
        Dict("name" => join(path, "/"), "value" => BenchmarkTools.time(est), "unit" => "ns", "extra" => extra)
    end
end

tune!(SUITE)
estimates = minimum(BenchmarkTools.run(SUITE; verbose = false))
if isempty(ARGS)
    previous = previous_result()
    report(estimates, previous)
    commit = readchomp(Cmd(`git rev-parse --short HEAD`; dir = @__DIR__))
    mkpath(RESULTS)
    BenchmarkTools.save(joinpath(RESULTS, format(now(), "yyyy-mm-dd_HHMMSS") * "_" * commit * ".json"), estimates)
else
    println("cpu: ", Sys.cpu_info()[1].model)
    report(estimates, nothing)
    write(ARGS[1], JSON.json(history_entries(estimates)))
end
