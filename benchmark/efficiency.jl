using BenchmarkTools: BenchmarkGroup, @benchmarkable

# The energy of `s` to a relative error of 1 %: chunks of steps until the binning error is
# below the target. The chain is seeded, so the number of steps is the same on every run and
# the time measures statistical throughput, not time per step.
function converge!(s, moves, E; chunk = 5_000, max_chunks = 2_000)
    for _ in 1:max_chunks
        measure!(s, moves, (E,); steps = chunk)
        e = estimate(E)
        e.error < 0.01 * abs(e.mean) && break
    end
    return E
end

function efficiency_setup(build)
    s, _, _ = build()
    moves = canonical_moves(s)
    thermalise!(s, moves; steps = 20_000)
    return s, moves, ThermodynamicEnergy(s)
end

# Efficiency / Energy to 1 % / <workload>: time for the default move set to bring the energy of the
# workload's system to 1 %, from a thermalised start.
function benchmark_efficiency!(SUITE::BenchmarkGroup)
    for (name, build) in pairs(WORKLOADS)
        SUITE["Efficiency"]["Energy to 1 %"][string(name)] =
            @benchmarkable converge!(x[1], x[2], x[3]) setup = (x = efficiency_setup($build)) evals = 1 samples = 5 seconds = 20
    end
    return SUITE
end
