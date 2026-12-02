# Run the suite and print median time, memory and allocations per benchmark. With an output
# path, save the minimum estimate of every benchmark, the format the benchmark tracker reads.
# Usage: julia --project=benchmark benchmark/run.jl [output.json]
using BenchmarkTools

include(joinpath(@__DIR__, "benchmarks.jl"))

results = run(SUITE; verbose = false, seconds = 5)
for (path, trial) in sort(collect(BenchmarkTools.leaves(results)); by = first)
    m = median(trial)
    println(
        rpad(join(path, " / "), 50),
        lpad(BenchmarkTools.prettytime(time(m)), 12),
        lpad(BenchmarkTools.prettymemory(memory(m)), 12),
        lpad(string(allocs(m)), 10), " allocs",
    )
end
isempty(ARGS) || BenchmarkTools.save(ARGS[1], minimum(results))
