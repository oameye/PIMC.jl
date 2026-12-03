using BenchmarkTools: BenchmarkGroup, @benchmarkable

# Sweeps / Moves and observables / <workload>: 1000 steps of the full move set with its measurements every 10 steps,
# the end-to-end throughput of a production run. Every sample starts from a copy of the same
# configuration, moves, measurements and generator, so it runs the same trajectory.
function benchmark_sweeps!(SUITE::BenchmarkGroup)
    for (name, build) in pairs(WORKLOADS)
        start = thermalised(build)
        SUITE["Sweeps"]["Moves and observables"][string(name)] =
            @benchmarkable measure!(x[1], x[2], x[3]; steps = 1_000) setup = (x = deepcopy($start)) evals = 1 seconds = 1
    end
    return SUITE
end
