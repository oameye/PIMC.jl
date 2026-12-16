# The calls TrimTrace records and compiles with --trim=safe (`make trim`). Every shared
# workload goes through every public entry point once, and so does a pairwise cover of the
# factors a `System` is specialised on: potential, prepared interaction (one per type, built
# once), action, and ensemble with its default moves. Every pair of values of two factors
# meets in some system, which is where one factor's code is called with another's types
# (the total force of TakahashiImada on a pair potential, a worm move on a pair table); the
# dimension, the couplings and the table sizes are data and change no signature. A run of a
# thousand steps makes the same calls as a long one, so this file takes seconds of running
# where the test suite takes minutes. A new public feature enters through a workload
# (workloads/workloads.jl), `INTERACTIONS` or a call below.
using PathIntegralMonteCarlo
using PathIntegralMonteCarlo: BinningAccumulator, RatioAccumulator, HistogramAccumulator, add_numerator!, add_denominator!, end_sample!, pool!, replica_seed, observe!, check_invariants, levy_bridge!, torus_log_propagator, prepare_interaction, is_applicable
using PathIntegralMonteCarlo: potential, virial, potential_and_gradient!, hessian!, has_gradient, has_hessian, is_confining, is_rotation_invariant, cloud_size,
    check_dimension, periods, is_inversion_symmetric
using PathIntegralMonteCarlo: pair_action, pair_action_derivative, pair_virial, pair_action_virial, has_pair_action_virial, pair_action_gradients, has_pair_action_gradients, pair_gradient, pair_hessian, link_geometry, interaction_range, has_virial, has_hessian, is_exact_propagator,
    pair_potential, pair_potential_derivative, pair_potential_second_derivative, core_radius
using PathIntegralMonteCarlo: ChainFirst, ChainLast, HostLoop, PhiloxStream, philox4x32, uniform, normal
using Random: Xoshiro
include(joinpath(@__DIR__, "..", "..", "workloads", "workloads.jl"))
include(joinpath(@__DIR__, "pairwise_cover.jl"))

# The read-out `f(o)`, or nothing when it refuses with an `ArgumentError` the samples taken so
# far: fewer than two, or none in the sector of its denominator. A short chain on a system
# that rarely closes its worm meets that refusal, which is the contract and not a failure.
function read_out(f, o)
    try
        return f(o)
    catch e
        e isa ArgumentError || rethrow()
        return nothing
    end
end

# Every public call on a system with its moves and observables.
function exercise(s, moves, observables; steps = 2_000, until::Bool = false)
    thermalise!(s, moves; steps)
    # a sector weight that has not settled is tuned on until measure! accepts it
    for _ in 1:400
        try
            measure!(s, moves, (); steps = 0)
            break
        catch e
            e isa ArgumentError || rethrow()
            thermalise!(s, moves; steps)
        end
    end
    measure!(s, moves, observables; steps, every = 5)
    measure!(s, moves, (); steps = 10)
    # the rule reads the move counters, which exist whatever the samples of the observables
    until && measure!(s, moves, observables, Until(o -> attempts(first(moves)) > 0; chunk = 100, min_steps = 100); steps = 300, every = 5)
    for o in observables
        sample_count(o)
        observe!(o, s)
        hasmethod(estimate, Tuple{typeof(o)}) && read_out(estimate, o)
        hasmethod(distribution, Tuple{typeof(o)}) && read_out(distribution, o)
        hasmethod(covariance, Tuple{typeof(o)}) && read_out(o -> covariance(o; points = 1:2), o)
        hasmethod(natural_orbital, Tuple{typeof(o)}) && read_out(natural_orbital, o)
        hasmethod(occupations, Tuple{typeof(o)}) && read_out(occupations, o)
        hasmethod(coherence, Tuple{typeof(o), Int, Int}) && read_out(o -> coherence(o, 1, 2), o)
    end
    # a function of two observables: it refuses a fixed particle number or a dimension above one
    for n in filter(o -> o isa ParticleNumber, observables), w in filter(o -> o isa WindingNumber, observables)
        read_out(_ -> luttinger_parameter(n, w), nothing)
    end
    for m in moves
        move_size(m), acceptance_rate(m), attempts(m)
        m isa OpenClose && sector_weight(m)
    end
    nparticles(s), nslices(s), timestep(s), rng_seed(s), sector(s), positions(s), permutation(s), worm_gap(s), sampling_interval(s)
    check_invariants(s)
    for m in moves
        is_applicable(m, Sector.Z), is_applicable(m, Sector.G)
    end
    if any(m -> m isa OpenClose, moves)
        to_sector!(s, moves, Sector.G)
        worm_head(s), worm_tail(s), worm_gap(s)
        to_sector!(s, moves, Sector.Z; max_steps = 100_000_000)
        # canonical systems have no chemical potential, and one round rarely converges
        try
            chemical_potential(s)
            tune_chemical_potential!(s, moves; target = 1.0, steps = 200, every = 5, max_rounds = 1)
        catch e
            e isa Union{ArgumentError, ErrorException} || rethrow()
        end
    end
    return nothing
end

# Replicas on both executors, the pooling of every observable and the error between replicas.
function exercise_replicas(s, moves, observables)
    for executor in (SerialEx(), ThreadedEx())
        r = Replicas(s, moves; count = 2)
        thermalise!(r; steps = 200, executor)
        measure!(r, observables; steps = 200, every = 5, executor)
        length(r)
        for o in observables
            sample_count(o)
            hasmethod(estimate, Tuple{typeof(o)}) && read_out(estimate, o)
            hasmethod(distribution, Tuple{typeof(o)}) && read_out(distribution, o)
            hasmethod(replica_error, Tuple{typeof(o)}) && read_out(replica_error, o)
        end
    end
    replica_seed(rng_seed(s), 1)
    Replicas(s, moves; count = 2, offset = 2, executor = SerialEx())
    next_allocation([0.2, 0.5, 0.1], [2, 2, 2])
    next_allocation([0.2, 0.5, 0.1], [2, 2, 2], 0.3)
    next_allocation([0.2, 0.5, 0.1], [2, 2, 2], [0.1, 0.4, 0.2])
    return nothing
end

function exercise_state_io(s, moves, observables)
    buf = IOBuffer()
    write_state(buf, s, moves, observables)
    seekstart(buf)
    read_state!(buf, s, moves, observables)
    seekstart(buf)
    read_observables!(buf, observables)
    seekstart(buf)
    pool_state!(observables, buf)
    mktempdir() do dir
        path = joinpath(dir, "state.bin")
        save_state(path, s, moves, observables)
        load_state!(path, s, moves, observables)
        pool_state!(observables, path)
        run_checkpointed!(path, s, moves, observables; total_steps = 20, chunk_steps = 10, every = 5, wall_seconds = 60.0)
    end
    return nothing
end

# Representative workloads for `Until` and `Replicas` (`SerialEx`/`ThreadedEx`), covering every
# ensemble, action and observable accumulator family without multiplying every workload's
# `measure!` signature across executors.
const REPLICA_WORKLOADS = (
    :pair_N2_M10, :worm_N4_M16, :grand_canonical_N2_M10,
    :takahashi_worm_pair_N3_M8, :chin_grand_canonical_pair_N2_M8, :ewald_coulomb_N4_M8,
)
for (name, build) in pairs(WORKLOADS)
    rep = name in REPLICA_WORKLOADS
    exercise(build(; seed = 1)...; until = rep)
    rep && exercise_replicas(build(; seed = 1)...)
end
let (s, moves, observables) = pair_N2_M10(; seed = 1)
    measure!(Replicas(s, moves; count = 2), NamedTuple{(:E, :C)}((observables[1], observables[4])); steps = 100)
    exercise_state_io(s, moves, observables)
    exercise_state_io(s, moves, NamedTuple{(:E, :C)}((observables[1], observables[4])))
end
let (s, moves, observables) = grand_canonical_N2_M10(; seed = 1)
    thermalise!(s, moves; steps = 200)
    measure!(s, moves, observables; steps = 100, every = 5)
    exercise_state_io(s, moves, observables)
end

# The replicas run as a batch of chains by KernelEx on the CPU threads, in both layouts, with
# shared choices and with choices of its own, and the counter-based streams of its chains.
for layout in (ChainLast(), ChainFirst()), shared_choices in (true, false)
    s = System(HarmonicTrap(1.0), HarmonicInteraction(0.5); N = 3, M = 8, β = 1.0, L = 16.0, seed = 6, initial_extent = 2.0)
    ex = KernelEx(HostLoop(); layout, shared_choices)
    r = Replicas(s, (Displace(1.0), Reshape(4), Permute(4)); count = 3, executor = ex)
    o = (ThermodynamicEnergy(s),)
    thermalise!(r; steps = 500, executor = ex)
    measure!(r, o; steps = 500, every = 5, executor = ex)
    estimate(o[1]), replica_error(o[1])
end
let
    s = System(HarmonicTrap(1.0), HarmonicInteraction(0.5); N = 2, M = 8, β = 1.0, L = 16.0, seed = 7, initial_extent = 2.0)
    ex = KernelEx(HostLoop(); layout = ChainFirst())
    tb = TemperingBatch(s, (Displace(1.0), Reshape(4), Permute(4)), [0.8, 1.2]; ladders = 2, executor = ex)
    thermalise!(tb; steps = 200, swap_every = 10, executor = ex)
    obs = [(ThermodynamicEnergy(s),) for _ in 1:2]
    measure!(tb, obs; steps = 200, every = 10, swap_every = 10, executor = ex)
    swap_rates(tb), round_trips(tb)
    estimate(obs[1][1]), replica_error(obs[1][1])
end
# Parallel tempering on SerialEx and ThreadedEx, population annealing, and checkerboard execution.
for executor in (SerialEx(), ThreadedEx())
    systems = [
        System(HarmonicTrap(1.0), HarmonicInteraction(0.5); N = 2, M = 8, β, L = 16.0, seed = 10 + i, initial_extent = 2.0)
            for (i, β) in enumerate((0.8, 1.2))
    ]
    t = Tempering(systems, (Displace(1.0), Reshape(4), Permute(4)))
    length(t), eachindex(t), t[1]
    thermalise!(t; steps = 200, swap_every = 10, executor)
    obs = [(ThermodynamicEnergy(si),) for si in systems]
    measure!(t, obs; steps = 200, every = 10, swap_every = 10, executor)
    swap_rates(t), round_trips(t)
    estimate(obs[1][1])
end
for executor in (SerialEx(), ThreadedEx(), KernelEx(HostLoop()))
    s = System(HarmonicTrap(1.0), HarmonicInteraction(0.5); N = 2, M = 8, β = 0.5, L = 16.0, seed = 12, initial_extent = 2.0)
    r = Replicas(s, (Displace(1.0), Reshape(4), Permute(4)); count = 3, executor)
    anneal!(r, [0.5, 0.8, 1.0]; steps_per_stage = 50, thermalise_initial = 50, executor)
end
let
    s = System(NoPotential(), NoInteraction(); N = 3, M = 8, β = 1.0, L = 8.0, dim = 2, seed = 13)
    ex = CheckerboardEx(HostLoop(); ncells = 4, worldline_sweeps = 1, permute_sweeps = 1, permute_slices = 2)
    r = Replicas(s, (Displace(1.0), Reshape(4), Permute(4)); count = 2, executor = ex)
    o = (ThermodynamicEnergy(s), WindingNumber(s))
    thermalise!(r; steps = 40, executor = ex)
    measure!(r, o; steps = 40, every = 4, executor = ex)
    estimate(o[1]), replica_error(o[1])
end
let
    s = System(HarmonicTrap(1.0), HarmonicInteraction(0.5); N = 2, M = 8, β = 1.0, L = 16.0, seed = 14, initial_extent = 2.0)
    moves = (MultiTryDisplace(1.0; trials = 4), Reshape(4), Permute(4))
    exercise(s, moves, (ThermodynamicEnergy(s),); steps = 200)
end
let
    s = System(NoPotential(), HarmonicInteraction(0.5); N = 3, M = 8, β = 1.0, L = 8.0, dim = 2, seed = 15)
    moves = (EventChainDisplace(1.0), Reshape(4), Permute(4))
    exercise(s, moves, (ThermodynamicEnergy(s), StructureFactor(s; nmax = 2)); steps = 200)
end
stream = PhiloxStream(1, 2, Ref(UInt64(0)))
uniform(stream), normal(stream), rand(stream, UInt64), rand(stream, Bool), rand(stream, 1:5)
philox4x32((0x00000001, 0x00000002, 0x00000003, 0x00000004), (0x00000005, 0x00000006))

# The observables of `builders` that the system accepts with the moves.
function accepted(builders, s)
    built = Any[]
    for builder in builders
        try
            push!(built, builder(s))
        catch e
            e isa ArgumentError || rethrow()
        end
    end
    return Tuple(built)
end

# One builder per observable, and the keyword and argument shapes of the constructors.
# Observables are specialised on the system, but a keyword is a value of one signature, so the
# shapes run on two systems below and the plain builders on every system of the cover.
# Observables whose `observe!` dispatches on the potential, interaction or action of a system;
# exercised on every system of the pairwise cover, while the full observable set runs on
# `WORKLOADS` and on the canonical and grand-canonical systems below.
cover_builders(moves) = (
    ThermodynamicEnergy, VirialEnergy, CentroidVirialEnergy, PairCorrelation, s -> GreensFunction(s, moves),
)
plain_builders(moves) = (
    ThermodynamicEnergy, VirialEnergy, CentroidVirialEnergy, PermutationCycles, WindingNumber, WindingSuperfluidFraction, RotationalSuperfluidFraction,
    Density, PairDistance, PairCorrelation, StructureFactor, DensityITCF, ParticleNumber, Compressibility, s -> GreensFunction(s, moves), s -> CondensateFraction(s, moves),
    s -> OneBodyDensityMatrix(s, moves), s -> RegionDensityMatrix(s, moves),
)
keyword_builders(moves) = (
    s -> CentroidVirialEnergy(s; window = 2),
    s -> WindingNumber(s; wmax = 3), s -> Density(s; nbins = 16), s -> PairDistance(s; nbins = 20),
    s -> PairDistance(s; rmax = 2.0), s -> PairDistance(s; nbins = 20, rmax = 2.0),
    s -> PairCorrelation(s; nbins = 20), s -> PairCorrelation(s; rmax = 2.0), s -> PairCorrelation(s; nbins = 20, rmax = 2.0),
    s -> StructureFactor(s; nmax = 2), s -> StructureFactor(s, MomentumGrid(); nmax = 2),
    s -> WindingSuperfluidFraction(s, Cells(8)),
    s -> RotationalSuperfluidFraction(s; nbins = 10), s -> RotationalSuperfluidFraction(s; rmax = 2.0),
    s -> RotationalSuperfluidFraction(s; nbins = 10, rmax = 2.0),
    s -> GreensFunction(s, moves; nmax = 2), s -> GreensFunction(s, moves; nmax = 2, regrowths = 0),
    s -> GreensFunction(s, moves, MomentumGrid(); nmax = 2), s -> GreensFunction(s, moves, MomentumGrid(); nmax = 2, regrowths = 0),
    s -> DensityITCF(s; nmax = 0), s -> DensityITCF(s; nmax = 2), s -> DensityITCF(s, MomentumGrid(); nmax = 2),
    s -> OneBodyDensityMatrix(s, moves; nbins = 10), s -> OneBodyDensityMatrix(s, moves; rmax = 2.0),
    s -> OneBodyDensityMatrix(s, moves; nbins = 10, rmax = 2.0), s -> OneBodyDensityMatrix(s, moves; regrowths = 0),
    s -> RegionDensityMatrix(s, moves, Cells(4)), s -> RegionDensityMatrix(s, moves, [Shell(zeros(size(positions(s), 1)); rmax = 1.0), Shell(fill(2.0, size(positions(s), 1)); rmax = 1.0)]),
)

# The interactions of `INTERACTIONS` as `System` holds them: prepared once at the time step and
# kinetic scale of the cover (β/M = 1/4, λ = 1/2), one per prepared type. Dimension, coupling,
# core and table are values of a type, so the first entry of each type stands for the others
# (the helium and hard-core tables are one `PairPotentialPropagator`).
const COVER_STEP, COVER_λ = 0.25, 0.5
specified_cases = []
prepared_cases = []
for (specified, dim) in INTERACTIONS
    any(c -> typeof(c[1]) === typeof(specified), specified_cases) && continue
    U = prepare_interaction(specified, dim, COVER_STEP, COVER_λ, 8.0)
    push!(specified_cases, (specified, dim, U))
    any(c -> typeof(c[3]) === typeof(U), prepared_cases) || push!(prepared_cases, (specified, dim, U))
end

# The box of 8 holds four periods of the lattice, six cloud sizes of the trap on each side and
# twice the range of the contact and the pair-potential tables.
potentials = (NoPotential(), HarmonicTrap(1.0), OpticalLattice(4.0, lattice_angles(1); scale = 0.5), StandingWaves(4.0, [0.0, π / 2]; spacing = 2.0))
actions = (Primitive(), TakahashiImada(), Chin())
modes = ((Canonical(), canonical_moves), (Canonical(), worm_moves), (GrandCanonical(0.5; capacity = 4), worm_moves))
cover_system(V, U, dim, action, ensemble) = System(V, U; N = 3, M = 8, β = 2.0, L = 8.0, dim, action, ensemble, seed = 3)

built = Any[]
pairwise_cover((length(potentials), length(prepared_cases), length(actions), length(modes))) do (v, u, a, m)
    ensemble, default = modes[m]
    s = try
        cover_system(potentials[v], prepared_cases[u][3], prepared_cases[u][2], actions[a], ensemble)
    catch e
        e isa ArgumentError || rethrow()
        return false
    end
    push!(built, (s, default(s)))
    return true
end
for (s, moves) in built
    exercise(s, moves, accepted(cover_builders(moves), s); steps = 200)
end

# The keyword and argument shapes of the observables, on a canonical and a grand-canonical system.
# Exercised in two groups so no observable tuple exceeds Julia's 32-element `Base.tail` splat limit.
for ensemble in (Canonical(), GrandCanonical(0.5; capacity = 4))
    s = cover_system(HarmonicTrap(1.0), HarmonicInteraction(0.5), 2, Primitive(), ensemble)
    moves = worm_moves(s)
    for builders in (plain_builders(moves), keyword_builders(moves))
        exercise(s, moves, accepted(builders, s); steps = 500)
    end
end

# The remaining shapes of the constructors: the time step in place of the bead count, the
# keywords of a system, of the moves and of the interactions.
System(HarmonicTrap(1.0); N = 2, β = 1.0, τ = 0.125, L = 16.0, λ = 0.5, dim = 3, seed = 4, initial_extent = 1.0)
System(NoPotential(); N = 2, M = 8, β = 1.0, L = 4.0, dim = 1)
System(NoPotential(); N = 2, M = 8, β = 1.0, L = 4.0, dim = 1, ensemble = Canonical())
System(NoPotential(); N = 0, M = 8, β = 1.0, L = 4.0, dim = 1, ensemble = GrandCanonical(-1; capacity = 3))
Displace(1.0; weight = 2), Displace(1.0; weight = 2.0), MultiTryDisplace(1.0; trials = 4, weight = 2), EventChainDisplace(1.0; weight = 2), Reshape(4; weight = 2), Reshape(4; target = (0.3, 0.5), scale = 1.25), Permute(4; weight = 2), Permute(4; weight = 2.0)
OpenClose(4), OpenClose(4; sector_weight = 0.3, weight = 2), AdvanceRecede(3; weight = 2), Swap(4; weight = 2)
ContactInteraction(1.0; rmax = 1.0), ContactInteraction(1.0; rmax = 1.0, rtol = 1.0e-6)
OpticalLattice(4.0, [2π, 0.0, -2π], [0.0, 2π, 0.0])

# The extension interface: what a user potential or interaction implements, on the shipped ones.
x, g, H = [0.3, -0.2], zeros(2), zeros(2, 2)
for V in (NoPotential(), HarmonicTrap(1.0), OpticalLattice(4.0, lattice_angles(25)), OpticalLattice(4.0, [2π * k / 3 for k in 0:2]), StandingWaves(4.0, (0:3) .* (π / 4)))
    potential(V, x), virial(V, x), is_confining(V), is_rotation_invariant(V), cloud_size(V, 0.5, 1.0), check_dimension(V, 2), periods(V)
    has_gradient(V) && potential_and_gradient!(g, V, x)
    has_hessian(V) && hessian!(H, V, x)
    if PathIntegralMonteCarlo.has_parameter_derivative(V)
        PathIntegralMonteCarlo.potential_parameter_derivative(V, x)
        PathIntegralMonteCarlo.potential_and_gradient_parameter_derivative!(g, V, x)
    end
    V isa OpticalLattice && is_inversion_symmetric(V)
end
PathIntegralMonteCarlo.scaled_besseli(1.3, 2.0), PathIntegralMonteCarlo.scaled_besseli_slope(1.3, 2.0)
pair_potential(AzizPotential(), 3.0), core_radius(AzizPotential())
pair_potential(HardCorePotential(0.3), 0.5), core_radius(HardCorePotential(0.3))
let
    r_u = collect(range(0.0, 4.0; length = 17))
    r_nu = [0.0, 0.2, 0.5, 1.0, 2.0, 4.0]
    for rv in (r_u, r_nu)
        Vtab = TabulatedPairPotential(rv, [pair_potential(AzizPotential(), r) for r in rv])
        pair_potential(Vtab, 2.5), pair_potential_derivative(Vtab, 2.5), pair_potential_second_derivative(Vtab, 2.5), core_radius(Vtab)
    end
    io = IOBuffer("AZIZ\nN 4 R 1.0 4.0\n\n1 1.0 10.0 -5.0\n2 2.0 2.0 -2.0\n3 3.0 0.5 -0.5\n4 4.0 0.0 0.0\n")
    Vlam = read_lammps_table(io; section = "AZIZ")
    pair_potential(Vlam, 2.5)
end
for (specified, dim, U) in specified_cases
    interaction_range(specified), is_exact_propagator(specified), has_virial(specified)
    prepare_interaction(U, dim, COVER_STEP, COVER_λ, 8.0)
    if PathIntegralMonteCarlo.is_anisotropic(U)
        PathIntegralMonteCarlo.bead_term_vec(U, 0.5, -0.4, 0.6)
        PathIntegralMonteCarlo.has_vector_gradient(U) && PathIntegralMonteCarlo.pair_value_and_gradient_vec(U, 0.5, -0.4, 0.6)
        PathIntegralMonteCarlo.interaction_self_energy(U)
    else
        pair_action(U, 0.5, 0.6, 0.02, 0.1, 0.5), pair_action_derivative(U, 0.5, 0.6, 0.02, 0.1, 0.5)
    end
    if has_virial(U)
        has_pair_action_virial(U) ? pair_action_virial(U, 0.5, 0.6, 0.02, 0.1, 0.5) : pair_virial(U, 0.5)
    end
    has_pair_action_gradients(U) && pair_action_gradients(U, 0.5, 0.6, 0.02, 0.1, 0.5)
    has_gradient(U) && pair_gradient(U, 0.5)
    has_hessian(U) && pair_hessian(U, 0.5)
    if PathIntegralMonteCarlo.has_parameter_derivative(U)
        PathIntegralMonteCarlo.pair_action_parameter_derivative(U, 0.5, 0.6, 0.02, 0.1, 0.5)
        PathIntegralMonteCarlo.has_pair_action_mixed_derivative(U) && PathIntegralMonteCarlo.pair_action_mixed_derivative(U, 0.5, 0.6, 0.02, 0.1, 0.5)
        PathIntegralMonteCarlo.pair_gradient_parameter_derivative(U, 0.5)
        PathIntegralMonteCarlo.interaction_self_energy_parameter_derivative(U)
    end
    interaction_range(U), is_exact_propagator(U)
    link_geometry(U, [0.3, 0.1], [0.5, -0.2], [-0.2, 0.0], [0.1, 0.1], zeros(2), 4.0)
    link_geometry(U, [0.1, 0.0], [0.4, 0.0], [0.0, 0.0], [-0.3, 0.0], zeros(2), 1.0)   # moving apart past the antipode
end

# The same functions on the arguments a user observable passes: a bead of `positions(s)`,
# and a column of a matrix or of a three-dimensional array of its own.
held = System(HarmonicTrap(1.0); N = 2, M = 8, β = 1.0, L = 16.0, seed = 5)
beads, column = zeros(2, 8, 2), zeros(2, 9)
for V in (NoPotential(), HarmonicTrap(1.0), OpticalLattice(4.0, lattice_angles(1)), StandingWaves(4.0, [0.0, π / 2]))
    potential(V, view(positions(held), :, 1, 1))
    for bead in (view(beads, :, 1, 1), view(column, :, 1))
        potential(V, bead), virial(V, bead)
        has_gradient(V) && potential_and_gradient!(g, V, bead)
        has_hessian(V) && hessian!(H, V, bead)
    end
end
bridge = zeros(2, 9)
levy_bridge!(Xoshiro(1), bridge, 8.0, 0.1, 0.5)
torus_log_propagator(view(bridge, :, 1), view(bridge, :, 9), 8.0, 0.5, 0.8)

acc = BinningAccumulator()
foreach(k -> push!(acc, sin(k)), 1:100)
estimate(acc), length(acc)
ratio = RatioAccumulator()
foreach(k -> push!(ratio, sin(k), 2.0 + cos(k)), 1:100)
estimate(ratio), length(ratio)
for denominators in (1, 4)
    histogram = HistogramAccumulator(4; denominators)
    for k in 1:100
        add_numerator!(histogram, mod1(k, 4), sin(k))
        add_denominator!(histogram, mod1(k, denominators), 2.0)
        end_sample!(histogram)
    end
    estimate(histogram), length(histogram)
end

# Pooling and the error between replicas of the bare accumulators.
for build in (BinningAccumulator, RatioAccumulator)
    parts = map(1:3) do p
        acc = build()
        for k in 1:100
            build === BinningAccumulator ? push!(acc, sin(k * p)) : push!(acc, sin(k * p), 2.0 + cos(k))
        end
        acc
    end
    pooled = foldl(pool!, parts; init = build())
    estimate(pooled), length(pooled), replica_error(pooled)
end
pooled = HistogramAccumulator(4)
for p in 1:2
    histogram = HistogramAccumulator(4)
    for k in 1:(100 * p)
        add_numerator!(histogram, mod1(k, 4), sin(k))
        add_denominator!(histogram, 1, 2.0)
        end_sample!(histogram)
    end
    pool!(pooled, histogram)
end
estimate(pooled), length(pooled)
