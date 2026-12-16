# End-to-end efficiency benchmark: wall time to a fixed relative statistical error
# (steps to target * time per step), comparing ThermodynamicEnergy, VirialEnergy and
# CentroidVirialEnergy across M and representative physics targets (2D periodic optical
# lattice, 2D interacting trapped bosons, 2D periodic free bosons with winding and
# permutations, and 3D bulk He-4 baseline).
#
# Usage:
#   julia --project=benchmark --threads=auto --gcthreads=1 benchmark/estimator_efficiency.jl
using PathIntegralMonteCarlo
using Printf: @printf

const BENCH_SEEDS = 1234:1237
const CHUNK_STEPS = 1_000
const MAX_STEPS = 10_000_000
const TIME_SEGMENT = 20_000
const VARIANCE_STEPS = 100_000

struct EfficiencyCase
    name::String
    build::Function
    moves::Function
    estimators::Tuple
    percent::Float64
    thermalise::Int
end

function build_lattice(M::Int; action = Primitive())
    V = OpticalLattice(4.0, lattice_angles(1); scale = 0.5)
    return (; seed) -> System(V; N = 16, M, β = 4.0, L = 8.0, action, seed)
end

function build_harmonic_interacting(M::Int)
    return (; seed) -> System(
        HarmonicTrap(1.0), HarmonicInteraction(2.0);
        N = 4, M, β = 2.0, L = 16.0, seed, initial_extent = 2.0,
    )
end

function build_free_periodic(M::Int)
    return (; seed) -> System(NoPotential(); N = 4, M, β = 1.0, L = 4.0, seed)
end

function build_helium_3d()
    U = PairPotentialInteraction(AzizPotential(); rmax = 3.5, ngrid = 40, nangle = 16, nsquare = 8)
    return (; seed) -> System(NoPotential(), U; N = 4, M = 20, β = 0.5, L = 7.2, dim = 3, λ = 6.0596, seed)
end

function build_helium_3d_sf(M::Int)
    N, n_dens = 8, 0.02198
    L = (N / n_dens)^(1 / 3)
    U = PrimitivePairInteraction(AzizPotential(); rmax = L / 2, cutoff = CutoffMode.ShiftedForce)
    return (; seed) -> System(NoPotential(), U; N, M, β = 0.5, L, dim = 3, λ = 6.0596, seed)
end

function build_contact_2d(M::Int)
    U = ContactInteraction(1.5; rmax = 2.2, ngrid = 80)
    return (; seed) -> System(NoPotential(), U; N = 4, M, β = 0.8, L = 5.0, dim = 2, λ = 0.5, seed)
end

function build_hardcore_3d_pair_prop(M::Int)
    U = PairPotentialInteraction(HardCorePotential(0.5); rmax = 2.5, ngrid = 48, nangle = 12, nsquare = 8)
    return (; seed) -> System(NoPotential(), U; N = 4, M, β = 0.8, L = 6.0, dim = 3, λ = 0.5, seed)
end

function build_helium_3d_pair_prop(M::Int)
    N, n_dens = 8, 0.02198
    L = (N / n_dens)^(1 / 3)
    U = PairPotentialInteraction(AzizPotential(); rmax = 3.5, ngrid = 64, nangle = 16, nsquare = 8, cutoff = CutoffMode.ShiftedForce)
    return (; seed) -> System(NoPotential(), U; N, M, β = 0.5, L, dim = 3, λ = 6.0596, seed)
end

const CASES = (
    EfficiencyCase(
        "2D OpticalLattice (N=16, M=25, Primitive)",
        build_lattice(25),
        canonical_moves,
        (ThermodynamicEnergy, CentroidVirialEnergy),
        1.0,
        50_000,
    ),
    EfficiencyCase(
        "2D OpticalLattice (N=16, M=50, Primitive)",
        build_lattice(50),
        canonical_moves,
        (ThermodynamicEnergy, CentroidVirialEnergy),
        1.0,
        50_000,
    ),
    EfficiencyCase(
        "2D OpticalLattice (N=16, M=100, Primitive)",
        build_lattice(100),
        canonical_moves,
        (ThermodynamicEnergy, CentroidVirialEnergy),
        1.0,
        50_000,
    ),
    EfficiencyCase(
        "2D OpticalLattice (N=16, M=25, TakahashiImada)",
        build_lattice(25; action = TakahashiImada()),
        canonical_moves,
        (ThermodynamicEnergy, CentroidVirialEnergy),
        1.0,
        50_000,
    ),
    EfficiencyCase(
        "2D Harmonic + Interaction (N=4, M=16, Primitive)",
        build_harmonic_interacting(16),
        canonical_moves,
        (ThermodynamicEnergy, VirialEnergy, CentroidVirialEnergy),
        1.0,
        30_000,
    ),
    EfficiencyCase(
        "2D Harmonic + Interaction (N=4, M=64, Primitive)",
        build_harmonic_interacting(64),
        canonical_moves,
        (ThermodynamicEnergy, VirialEnergy, CentroidVirialEnergy),
        1.0,
        30_000,
    ),
    EfficiencyCase(
        "2D Periodic Free Bosons (N=4, M=16, winding)",
        build_free_periodic(16),
        canonical_moves,
        (ThermodynamicEnergy, CentroidVirialEnergy),
        2.0,
        30_000,
    ),
    EfficiencyCase(
        "2D Periodic Free Bosons (N=4, M=64, winding)",
        build_free_periodic(64),
        canonical_moves,
        (ThermodynamicEnergy, CentroidVirialEnergy),
        2.0,
        30_000,
    ),
    EfficiencyCase(
        "3D Bulk He-4 Aziz (N=4, M=20, worm, baseline)",
        build_helium_3d(),
        worm_moves,
        (ThermodynamicEnergy,),
        2.0,
        50_000,
    ),
    EfficiencyCase(
        "3D Bulk He-4 Aziz ShiftedForce (N=8, M=20, Primitive)",
        build_helium_3d_sf(20),
        canonical_moves,
        (ThermodynamicEnergy, CentroidVirialEnergy),
        1.0,
        30_000,
    ),
    EfficiencyCase(
        "3D Bulk He-4 Aziz ShiftedForce (N=8, M=40, Primitive)",
        build_helium_3d_sf(40),
        canonical_moves,
        (ThermodynamicEnergy, CentroidVirialEnergy),
        1.0,
        30_000,
    ),
    EfficiencyCase(
        "3D Bulk He-4 Aziz ShiftedForce (N=8, M=80, Primitive)",
        build_helium_3d_sf(80),
        canonical_moves,
        (ThermodynamicEnergy, CentroidVirialEnergy),
        1.0,
        30_000,
    ),
    EfficiencyCase(
        "2D ContactPropagator (N=4, M=16, periodic)",
        build_contact_2d(16),
        canonical_moves,
        (ThermodynamicEnergy, CentroidVirialEnergy),
        1.0,
        30_000,
    ),
    EfficiencyCase(
        "2D ContactPropagator (N=4, M=32, periodic)",
        build_contact_2d(32),
        canonical_moves,
        (ThermodynamicEnergy, CentroidVirialEnergy),
        1.0,
        30_000,
    ),
    EfficiencyCase(
        "3D HardCore PairPotentialPropagator (N=4, M=16, periodic)",
        build_hardcore_3d_pair_prop(16),
        canonical_moves,
        (ThermodynamicEnergy, CentroidVirialEnergy),
        1.0,
        30_000,
    ),
    EfficiencyCase(
        "3D Bulk He-4 Aziz PairPotentialPropagator ShiftedForce (N=8, M=16)",
        build_helium_3d_pair_prop(16),
        canonical_moves,
        (ThermodynamicEnergy, CentroidVirialEnergy),
        2.0,
        30_000,
    ),
    EfficiencyCase(
        "3D Bulk He-4 Aziz PairPotentialPropagator ShiftedForce (N=8, M=32)",
        build_helium_3d_pair_prop(32),
        canonical_moves,
        (ThermodynamicEnergy, CentroidVirialEnergy),
        2.0,
        30_000,
    ),
)

function converged(obs, percent::Float64)
    e = estimate(obs)
    return e.error < percent / 100 * abs(e.mean) && e.effective_samples >= 200
end

function steps_to_target(start, est_type, percent::Float64)
    s, moves = deepcopy(start)
    obs = est_type(s)
    steps = 0
    while steps < MAX_STEPS
        measure!(s, moves, (obs,); steps = CHUNK_STEPS)
        steps += CHUNK_STEPS
        converged(obs, percent) && return steps
    end
    return MAX_STEPS
end

function fixed_budget_stats(start, est_type)
    s, moves = deepcopy(start)
    obs = est_type(s)
    measure!(s, moves, (obs,); steps = VARIANCE_STEPS)
    return estimate(obs)
end

function measure_time_per_step(start, est_type)
    best = Inf
    for _ in 1:3
        s, moves = deepcopy(start)
        obs = (est_type(s),)
        best = min(best, @elapsed measure!(s, moves, obs; steps = TIME_SEGMENT))
    end
    return best / TIME_SEGMENT
end

function run_case(c::EfficiencyCase)
    starts = fetch.(
        [
            Threads.@spawn begin
                s = $c.build(; seed)
                moves = $c.moves(s)
                thermalise!(s, moves; steps = $c.thermalise)
                (s, moves)
            end for seed in BENCH_SEEDS
        ]
    )

    println("\n=== $(c.name) (target: $(c.percent)% rel. error, $(length(BENCH_SEEDS)) seeds) ===")
    @printf(
        "%-22s %12s %10s %10s %10s %10s %10s %9s\n",
        "Estimator", "Mean +- Err", "ErrRatio", "VarRatio", "Steps(sum)", "ns/step", "Time(s)", "Speedup",
    )

    ref_err = NaN
    ref_time = NaN
    for est_type in c.estimators
        diag = fixed_budget_stats(starts[1], est_type)
        counts = fetch.([Threads.@spawn steps_to_target(st, $est_type, $c.percent) for st in starts])
        total_steps = sum(counts)
        sec_per_step = measure_time_per_step(starts[1], est_type)
        wall_s = total_steps * sec_per_step

        if isnan(ref_err)
            ref_err = diag.error
            ref_time = wall_s
        end
        err_ratio = ref_err / diag.error
        var_ratio = err_ratio^2
        speedup = ref_time / wall_s

        @printf(
            "%-22s %7.3f+-%5.3f %9.2fx %9.2fx %10d %9.1f %10.4f %8.2fx\n",
            string(nameof(est_type)), diag.mean, diag.error, err_ratio, var_ratio,
            total_steps, 1.0e9 * sec_per_step, wall_s, speedup,
        )
    end
    return nothing
end

function main()
    println("PathIntegralMonteCarlo.jl End-to-End Estimator Efficiency Benchmark")
    println("CPU: ", Sys.cpu_info()[1].model, " | Threads: ", Threads.nthreads())
    for c in CASES
        isempty(ARGS) || any(a -> occursin(a, c.name), ARGS) || continue
        run_case(c)
    end
    return nothing
end

main()
