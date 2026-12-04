using BenchmarkTools: BenchmarkGroup, @benchmarkable

const CHAINS_COUNT = 4

# A batch of the workload's chains with its own moves and the energy, or nothing when a batch
# does not take the workload (a move, an observable or an ensemble outside `Chains`).
function workload_batch(build)
    s, moves, _ = build(; seed = 1234)
    try
        return Chains(s, moves, (ThermodynamicEnergy(s),); count = CHAINS_COUNT)
    catch e
        e isa ArgumentError || rethrow()
        return nothing
    end
end

function chains_setup(build)
    b = workload_batch(build)
    thermalise!(b; steps = 20_000)
    return b
end

# The batch measured in chunks until its energy is known to `percent`, resting on at least 200
# effective samples. The chains are seeded, so the number of steps is the same on every run
# and the time measures effective samples per second of the batch, as `Efficiency` does for
# one chain.
function converge_batch!(b, percent)
    for _ in 1:2_000
        measure!(b; steps = 5_000)
        e = estimate(b, 1)
        e.error < percent / 100 * abs(e.mean) && e.effective_samples >= 200 && return b
    end
    return error("energy not converged to $percent % after 10,000,000 steps per chain")
end

# Chains / Energy to 1 %, CPU threads / <workload>: time for a batch of CHAINS_COUNT chains
# on the threads of the run to bring the energy of the workload to 1 % from a thermalised
# start, for every workload a batch takes.
function benchmark_chains!(SUITE::BenchmarkGroup)
    for (name, build) in pairs(WORKLOADS)
        isnothing(workload_batch(build)) && continue
        SUITE["Chains"]["Energy to 1 %, CPU threads"][string(name)] =
            @benchmarkable converge_batch!(b, 1) setup = (b = chains_setup($build)) evals = 1 samples = 3 seconds = 30
    end
    return SUITE
end
