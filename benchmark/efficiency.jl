# Efficiency: the wall time a default move set needs to bring an estimate to a fixed relative
# error, the speed headline of the suite. It is the product of two measurements that are kept
# apart, because they vary for different reasons
# (docs/architecture/decisions/0061-one-benchmark-suite.md):
#
# - Efficiency / Steps to target / <system>: the steps to the target, summed over the
#   EFFICIENCY_SEEDS chains. The count depends on the trajectory only, not on the hardware or
#   the number of threads, so the chains run side by side on the threads of the process. Its
#   spread from seed to seed (a coefficient of variation of 9 to 18 % per chain) is the
#   statistical error of the sum, recorded with it.
# - Efficiency / Time per step / <system>: the minimum over three runs of one fixed segment
#   of the first chain, on one thread, from a copy of its thermalised start. Deterministic,
#   so it resolves a change of the code to about 1 %.
# - Efficiency / Time to target / <system>: their product.
#
# When base and head give the same count on every seed, the trajectory is unchanged and the
# change of the time to target is that of the time per step.

using PathIntegralMonteCarlo

# Eight chains: the sum of their step counts has a seed error of 3 to 6 %, so a change of
# 10 % is two to three of its errors on every system.
const EFFICIENCY_SEEDS = 1234:1241
const EFFICIENCY_CHUNK = 1_000
const EFFICIENCY_MAX_STEPS = 50_000_000
const TIME_PER_STEP_SEGMENT = 50_000

# The Efficiency systems: the workload, the default move set it runs, the observable brought
# to `percent` relative error, and the thermalisation steps under that move set, after which
# the move sizes have settled.
# - ring_lattice_N20_M40: the production system of the thesis (lattice, contact, pruning and
#   the Takahashi-Imada action at once), to 2 %: 1 % takes about 6·10⁶ steps per chain,
#   twice the cost of the other six systems together.
# - contact_N8_M20 under the worm moves: a trapped contact gas in two dimensions.
# - helium_N4_M20: the squared Aziz table in three dimensions under the worm moves.
# - grand_canonical_contact_N4_M10: ⟨N⟩ of a dense grand-canonical cloud, where N changes
#   mostly through whole-worldline steps (ADR 0055); 2 %, where the 200 effective samples
#   rather than the error bound a run at 1 %.
# - lattice_N16_M100: the deep primitive lattice, the slowest to tune (ADR 0041, 0048, 0053);
#   its moves settle after 3·10⁵ steps (ADR 0048).
# - defaults_N3_M12: the setup a user writes first, the harmonic interaction over all pairs.
# - lieb_liniger_N4_M16: the one-dimensional contact gas with its exact pair action.
const EFFICIENCY_SYSTEMS = (
    (workload = :ring_lattice_N20_M40, moves = worm_moves, observable = ThermodynamicEnergy, percent = 2, thermalise = 100_000),
    (workload = :contact_N8_M20, moves = worm_moves, observable = ThermodynamicEnergy, percent = 1, thermalise = 100_000),
    (workload = :helium_N4_M20, moves = worm_moves, observable = ThermodynamicEnergy, percent = 1, thermalise = 100_000),
    (workload = :grand_canonical_contact_N4_M10, moves = worm_moves, observable = ParticleNumber, percent = 2, thermalise = 150_000),
    (workload = :lattice_N16_M100, moves = canonical_moves, observable = ThermodynamicEnergy, percent = 1, thermalise = 300_000),
    (workload = :defaults_N3_M12, moves = canonical_moves, observable = ThermodynamicEnergy, percent = 1, thermalise = 100_000),
    (workload = :lieb_liniger_N4_M16, moves = canonical_moves, observable = ThermodynamicEnergy, percent = 1, thermalise = 100_000),
)

efficiency_label(system) = string(system.workload, system.moves === worm_moves ? ", worm moves" : ", canonical moves")

# The estimate is known to `percent` relative error, resting on at least 200 effective
# samples, above which the error is calibrated.
function converged(observable, percent)
    sample_count(observable) >= 2 || return false
    e = estimate(observable)
    return e.error < percent / 100 * abs(e.mean) && e.effective_samples >= 200
end

# The steps a chain takes, in chunks of at least EFFICIENCY_CHUNK steps rounded up to a
# multiple of the sampling interval (a chunk shorter than the interval holds no sample), until
# its observable has converged. A chain that does not converge within EFFICIENCY_MAX_STEPS is
# an error, so that a truncated run is never recorded.
function steps_to_target!(s, moves, observable, percent)
    chunk = cld(EFFICIENCY_CHUNK, sampling_interval(s)) * sampling_interval(s)
    steps = 0
    while steps < EFFICIENCY_MAX_STEPS
        measure!(s, moves, (observable,); steps = chunk)
        steps += chunk
        converged(observable, percent) && return steps
    end
    return error("not converged to $percent % after $steps steps")
end

# One chain: the workload built with `seed`, thermalised under its move set, and run to the
# target. Returns a copy of the thermalised start and the step count.
function efficiency_chain(system, seed)
    s, _, _ = getfield(WORKLOADS, system.workload)(; seed)
    moves = system.moves(s)
    thermalise!(s, moves; steps = system.thermalise)
    start = deepcopy((s, moves))
    return start, steps_to_target!(s, moves, system.observable(s), system.percent)
end

# The seconds per step of a segment of TIME_PER_STEP_SEGMENT steps from `start`, the minimum
# over three copies, measured with the observable as in the step count.
function time_per_step(system, start)
    best = Inf
    for _ in 1:3
        s, moves = deepcopy(start)
        observables = (system.observable(s),)
        best = min(best, @elapsed measure!(s, moves, observables; steps = TIME_PER_STEP_SEGMENT))
    end
    return best / TIME_PER_STEP_SEGMENT
end

# The three Efficiency entries of every system, in the custom format of github-action-benchmark
# (benchmark/run.jl adds the CPU model to `extra`). The step count carries the count of every
# seed, which the comparison reads to tell an unchanged trajectory, and the seed error of the sum.
function efficiency_entries()
    entries = Dict{String, Any}[]
    for system in EFFICIENCY_SYSTEMS
        chains = fetch.([Threads.@spawn efficiency_chain($system, seed) for seed in EFFICIENCY_SEEDS])
        counts = last.(chains)
        K, total = length(counts), sum(counts)
        mean = total / K
        spread = sqrt(K * sum(c -> (c - mean)^2, counts) / (K - 1))
        seconds = time_per_step(system, first(first(chains)))
        label = efficiency_label(system)
        extra = "seeds=$(join(counts, ","))\nerror=$(round(spread; digits = 1))"
        push!(entries, Dict("name" => "Efficiency/Steps to target/$label", "value" => total, "unit" => "steps", "extra" => extra))
        push!(entries, Dict("name" => "Efficiency/Time per step/$label", "value" => 1.0e9 * seconds, "unit" => "ns", "extra" => ""))
        push!(entries, Dict("name" => "Efficiency/Time to target/$label", "value" => total * seconds, "unit" => "s", "extra" => extra))
    end
    return entries
end
