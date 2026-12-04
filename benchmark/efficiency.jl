using BenchmarkTools: BenchmarkGroup, @benchmarkable

const EFFICIENCY_SEEDS = (1234, 1235, 1236)

# The relative energy error, in percent, each workload is brought to: 1 % unless listed. The
# energy of grand_canonical_lattice_N2_M8 fluctuates with N, which runs from 0 to 8, so 1 %
# is beyond the step limit; 3 % costs about what 1 % costs the other workloads.
const ENERGY_TARGETS = (; grand_canonical_lattice_N2_M8 = 3)
energy_target(name::Symbol) = get(ENERGY_TARGETS, name, 1)

# The energy to a relative error of `percent`, resting on at least 200 effective samples,
# above which the error is calibrated.
function converged(observables, percent)
    e = estimate(only(observables))
    return e.error < percent / 100 * abs(e.mean) && e.effective_samples >= 200
end

# Every chain measured in chunks until its energy is known to `percent`, one chain per seed:
# the step count to a fixed error fluctuates from chain to chain, and the sum over seeds
# averages that out. The chains are seeded, so the number of steps is the same on every run
# and the time measures statistical throughput, not time per step. A chain that does not
# reach the target is an error, so that a truncated run is never recorded as a time.
function converge_all!(chains, percent)
    done(observables) = converged(observables, percent)
    for (s, moves, E) in chains
        measure!(s, moves, (E,), Until(done; chunk = 5_000, min_steps = 5_000); steps = 10_000_000)
        done((E,)) || error("energy not converged to $percent % after 10,000,000 steps")
    end
    return chains
end

function efficiency_setup(build, default_moves)
    return map(EFFICIENCY_SEEDS) do seed
        s, _, _ = build(; seed)
        moves = default_moves(s)
        thermalise!(s, moves; steps = 20_000)
        (s, moves, ThermodynamicEnergy(s))
    end
end

samples_worm(moves) = any(m -> m isa OpenClose, moves)

# Efficiency / Energy to <target> % / <workload>: time for the default move set to bring the
# energy of the workload's system to its target from a thermalised start, summed over the
# seeds. A workload built with worm moves runs `worm_moves` under its own scenario, the others
# `canonical_moves`.
function benchmark_efficiency!(SUITE::BenchmarkGroup)
    for (name, build) in pairs(WORKLOADS)
        percent = energy_target(name)
        worm = samples_worm(build()[2])
        scenario = worm ? "Energy to $percent %, worm moves" : "Energy to $percent %"
        default_moves = worm ? worm_moves : canonical_moves
        SUITE["Efficiency"][scenario][string(name)] =
            @benchmarkable converge_all!(x, $percent) setup = (x = efficiency_setup($build, $default_moves)) evals = 1 samples = 3 seconds = 30
    end
    return SUITE
end
