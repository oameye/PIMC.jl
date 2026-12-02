using BenchmarkTools: BenchmarkGroup, @benchmarkable

const EFFICIENCY_SEEDS = (1234, 1235, 1236)

# The energy of `s` to a relative error of 1 %: chunks of steps until the binning error is
# below the target. The chain is seeded, so the number of steps is the same on every run and
# the time measures statistical throughput, not time per step. A chain that does not reach
# the target is an error, so that a truncated run is never recorded as a time.
function converge!(s, moves, E; chunk = 5_000, max_chunks = 2_000)
    for _ in 1:max_chunks
        measure!(s, moves, (E,); steps = chunk)
        e = estimate(E)
        e.error < 0.01 * abs(e.mean) && return E
    end
    error("energy not converged to 1 % after $(chunk * max_chunks) steps")
end

# One chain per seed: the step count to a fixed error fluctuates from chain to chain, and
# the sum over seeds averages that out.
converge_all!(chains) = foreach(c -> converge!(c...), chains)

function efficiency_setup(build)
    return map(EFFICIENCY_SEEDS) do seed
        s, _, _ = build(; seed)
        moves = canonical_moves(s)
        thermalise!(s, moves; steps = 20_000)
        (s, moves, ThermodynamicEnergy(s))
    end
end

samples_worm(moves) = any(m -> m isa OpenClose, moves)

# Efficiency / Energy to 1 % / <workload>: time for `canonical_moves` to bring the energy of
# the workload's system to 1 % from a thermalised start, summed over the seeds. Worm
# workloads are left out: the worm set can stay in the G sector for a whole chunk, which
# leaves the energy without a sample.
function benchmark_efficiency!(SUITE::BenchmarkGroup)
    for (name, build) in pairs(WORKLOADS)
        samples_worm(build()[2]) && continue
        SUITE["Efficiency"]["Energy to 1 %"][string(name)] =
            @benchmarkable converge_all!(x) setup = (x = efficiency_setup($build)) evals = 1 samples = 3 seconds = 30
    end
    return SUITE
end
