using BenchmarkTools: BenchmarkGroup, @benchmarkable

# Sweeps / Moves and observables / <workload>: 1000 steps of the full move set with its measurements every 10 steps,
# the end-to-end throughput of a production run.
function benchmark_sweeps!(SUITE::BenchmarkGroup)
    for (name, build) in pairs(WORKLOADS)
        s, moves, measurements = thermalised(build)
        SUITE["Sweeps"]["Moves and observables"][string(name)] = @benchmarkable measure!($s, $moves, $measurements; steps = 1_000) seconds = 1
    end
    return SUITE
end
