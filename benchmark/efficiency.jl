using BenchmarkTools: BenchmarkGroup, @benchmarkable

const EFFICIENCY_SEEDS = (1234, 1235, 1236)

# The relative error, in percent, each workload's energy and each grand-canonical system's ⟨N⟩
# is brought to: 1 % unless listed. The energy of grand_canonical_lattice_N2_M8 fluctuates
# with N, which runs from 0 to 8, so 1 % is beyond the step limit; 3 % costs about what 1 %
# costs the other workloads. The three seeds of the dense contact cloud take about 6 s to
# bring ⟨N⟩ to 1 % and about 2 s to 2 %, where the 200 effective samples rather than the
# error bound the run.
const EFFICIENCY_TARGETS = (; grand_canonical_lattice_N2_M8 = 3, contact_cloud = 2)
efficiency_target(name::Symbol) = get(EFFICIENCY_TARGETS, name, 1)

# The energy or the particle number to a relative error of `percent`, resting on at least 200
# effective samples, above which the error is calibrated.
function converged(observables, percent)
    e = estimate(only(observables))
    return e.error < percent / 100 * abs(e.mean) && e.effective_samples >= 200
end

# Every chain measured in chunks of `chunk` steps until its observable is known to `percent`,
# one chain per seed: the step count to a fixed error fluctuates from chain to chain, and the
# sum over seeds averages that out. The chains are seeded, so the number of steps is the same
# on every run and the time measures statistical throughput, not time per step. A chain that
# does not reach the target within `steps` is an error, so that a truncated run is never
# recorded as a time.
function converge_all!(chains; percent, chunk::Int, steps::Int)
    done(observables) = converged(observables, percent)
    for (s, moves, observable) in chains
        measure!(s, moves, (observable,), Until(done; chunk, min_steps = chunk); steps)
        done((observable,)) || error("not converged to $percent % after $steps steps")
    end
    return chains
end

# Thermalisation steps of the setup under the default move sets, which is not timed: their
# move sizes have settled by then on every workload (16 seeds; lattice_N16_M100, the slowest,
# reaches its tuned Displace step of about 0.3 and Reshape window of about 94 of 99 slices
# after 3·10⁵ steps).
const EFFICIENCY_THERMALISATION = 300_000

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

# Efficiency / Energy to <target> % / <workload>: time for the default move set to bring the
# energy of the workload's system to its target from a thermalised start, summed over the
# seeds. A workload built with worm moves runs `worm_moves` under its own scenario, the others
# `canonical_moves`. Efficiency / Particle number to <target> % / <system>: the same for ⟨N⟩
# of a grand-canonical system.
function benchmark_efficiency!(SUITE::BenchmarkGroup)
    for (name, build) in pairs(WORKLOADS)
        percent = efficiency_target(name)
        worm = samples_worm(build()[2])
        scenario = worm ? "Energy to $percent %, worm moves" : "Energy to $percent %"
        default_moves = worm ? worm_moves : canonical_moves
        system = seed -> first(build(; seed))
        SUITE["Efficiency"][scenario][string(name)] = @benchmarkable converge_all!(x; percent = $percent, chunk = 5_000, steps = 10_000_000) setup =
            (x = efficiency_setup($system, $default_moves, ThermodynamicEnergy; thermalise = EFFICIENCY_THERMALISATION)) evals = 1 samples = 3 seconds = 30
    end
    for (name, (label, system, thermalise, chunk)) in pairs(PARTICLE_NUMBER_SYSTEMS)
        percent = efficiency_target(name)
        SUITE["Efficiency"]["Particle number to $percent %"][label] = @benchmarkable converge_all!(x; percent = $percent, chunk = $chunk, steps = 100_000_000) setup =
            (x = efficiency_setup($system, insert_moves, ParticleNumber; thermalise = $thermalise)) evals = 1 samples = 3 seconds = 30
    end
    return SUITE
end

# Ideal bosons in the unit trap, a cloud of radius about 1.5, in a box of side 40 at μ = 0
# (⟨N⟩ ≈ 1.2): the particle number changes only through Insert and Remove, and the time to
# know ⟨N⟩ shows how many inserts land where they are accepted.
small_trapped_cloud(seed) =
    System(HarmonicTrap(1.0); N = 1, M = 10, β = 1.0, L = 40.0, dim = 2, seed, ensemble = GrandCanonical(0.0; capacity = 16))
insert_moves(::System) = (OpenClose(5; weight = 4), AdvanceRecede(3), Swap(4), Reshape(4), Displace(1.0))

# A dense repulsive cloud, ⟨N⟩ ≈ 12 at μ = 3 in the unit trap with the strongest contact
# coupling inside its validity range: the worm mostly sits in an exchange cycle, where N
# changes through the whole-worldline steps of AdvanceRecede rather than through Insert and
# Remove (docs/architecture/decisions/0055-advance-recede-by-a-whole-worldline.md).
contact_cloud(seed) = System(
    HarmonicTrap(1.0), ContactInteraction(2.0; rmax = 3.0); N = 4, M = 10, β = 1.0, L = 16.0, dim = 2, seed,
    ensemble = GrandCanonical(3.0; capacity = 64),
)

# The grand-canonical systems whose ⟨N⟩ is converged: name => (parameter label, system of a
# seed, thermalisation steps, steps per convergence check).
const PARTICLE_NUMBER_SYSTEMS = (;
    small_trapped_cloud = ("trap, small cloud, d = 2, L = 40", small_trapped_cloud, 50_000, 50_000),
    contact_cloud = ("trap, contact cloud, d = 2, L = 16, ⟨N⟩ = 12", contact_cloud, 150_000, 20_000),
)
