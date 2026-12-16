using BenchmarkTools: BenchmarkGroup, @benchmarkable
using PathIntegralMonteCarlo

# Replicas / Threads / <workload>: 1000 steps of the full move set with its measurements on
# every replica, one replica per thread on `ThreadedEx`, merged. The time is that of the
# slowest replica plus the merge; it equals the time of Sweeps / Moves and observables of the
# workload when the threads are free, so a gap shows what the scheduler and the memory cost.
function benchmark_replicas!(SUITE::BenchmarkGroup, starts)
    for name in (:pair_N2_M10,)
        start = starts[name]
        SUITE["Replicas"]["Threads"][string(name)] =
            @benchmarkable measure!(x[1], x[2]; steps = 1_000) setup = (x = (Replicas($start[1], $start[2]; count = Threads.nthreads()), deepcopy($start[3]))) evals = 1 seconds = 1
    end
    return SUITE
end
