using BenchmarkTools: BenchmarkGroup, @benchmarkable

const EFFICIENCY_SEEDS = (1234, 1235, 1236)

# The energy or the particle number to a relative error of 1 %, resting on at least 200
# effective samples, above which the error is calibrated.
function one_percent(observables)
    e = estimate(only(observables))
    return e.error < 0.01 * abs(e.mean) && e.effective_samples >= 200
end

# Every chain measured in chunks of `chunk` steps until its observable is known to 1 %, one
# chain per seed: the step count to a fixed error fluctuates from chain to chain, and the sum
# over seeds averages that out. The chains are seeded, so the number of steps is the same on
# every run and the time measures statistical throughput, not time per step. A chain that
# does not reach the target within `steps` is an error, so that a truncated run is never
# recorded as a time.
function converge_all!(chains; chunk::Int, steps::Int)
    for (s, moves, observable) in chains
        measure!(s, moves, (observable,), Until(one_percent; chunk, min_steps = chunk); steps)
        one_percent((observable,)) || error("not converged to 1 % after $steps steps")
    end
    return chains
end

# One chain per seed: the system `system(seed)`, thermalised for `thermalise` steps under
# `moves(s)`, with the observable `observable(s)` to converge.
function efficiency_setup(system, moves, observable; thermalise::Int)
    return map(EFFICIENCY_SEEDS) do seed
        s = system(seed)
        m = moves(s)
        thermalise!(s, m; steps = thermalise)
        (s, m, observable(s))
    end
end

samples_worm(moves) = any(m -> m isa OpenClose, moves)

# Efficiency / Energy to 1 % / <workload>: time for the default move set to bring the energy
# of the workload's system to 1 % from a thermalised start, summed over the seeds. A workload
# built with worm moves runs `worm_moves` under its own scenario, the others `canonical_moves`.
# Efficiency / Particle number to 1 % / <system>: the same for ⟨N⟩ of a grand-canonical system.
function benchmark_efficiency!(SUITE::BenchmarkGroup)
    for (name, build) in pairs(WORKLOADS)
        scenario, default_moves = samples_worm(build()[2]) ? ("Energy to 1 %, worm moves", worm_moves) :
            ("Energy to 1 %", canonical_moves)
        system = seed -> first(build(; seed))
        SUITE["Efficiency"][scenario][string(name)] = @benchmarkable converge_all!(x; chunk = 5_000, steps = 10_000_000) setup =
            (x = efficiency_setup($system, $default_moves, ThermodynamicEnergy; thermalise = 20_000)) evals = 1 samples = 3 seconds = 30
    end
    SUITE["Efficiency"]["Particle number to 1 %"]["trap, small cloud, d = 2, L = 40"] = @benchmarkable converge_all!(x; chunk = 50_000, steps = 100_000_000) setup =
        (x = efficiency_setup(small_trapped_cloud, insert_moves, ParticleNumber; thermalise = 50_000)) evals = 1 samples = 3 seconds = 30
    return SUITE
end

# Ideal bosons in the unit trap, a cloud of radius about 1.5, in a box of side 40 at μ = 0
# (⟨N⟩ ≈ 1.2): the particle number changes only through Insert and Remove, and the time to
# know ⟨N⟩ shows how many inserts land where they are accepted.
small_trapped_cloud(seed) =
    System(HarmonicTrap(1.0); N = 1, M = 10, β = 1.0, L = 40.0, dim = 2, seed, ensemble = GrandCanonical(0.0; capacity = 16))
insert_moves(::System) = (OpenClose(5; weight = 4), AdvanceRecede(3), Swap(4), Reshape(4), Displace(1.0))
