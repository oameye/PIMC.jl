# The calls TrimTrace records and compiles with --trim=safe (`make trim`). Every shared
# workload, and every combination of potential, interaction and action that a `System`
# accepts, goes through every public entry point once. A run of a few thousand steps makes
# the same calls as a long one, so this file takes seconds where the test suite takes
# minutes. A new public feature enters through a workload (workloads/workloads.jl) or a
# call below.
using PIMC
using PIMC: BinningAccumulator, RatioAccumulator, HistogramAccumulator, add_numerator!, add_denominator!, end_sample!, observe!, check_invariants, levy_bridge!, torus_log_propagator, prepare_interaction, is_applicable
using PIMC: potential, virial, potential_and_gradient!, hessian!, has_gradient, has_hessian, is_confining, cloud_size,
    check_dimension, periods, is_inversion_symmetric
using PIMC: pair_action, pair_action_derivative, pair_virial, link_geometry, interaction_range, has_virial, is_exact_propagator,
    pair_potential, core_radius
using Random: Xoshiro
include(joinpath(@__DIR__, "..", "..", "workloads", "workloads.jl"))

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
function exercise(s, moves, observables; steps = 2_000)
    thermalise!(s, moves; steps)
    measure!(s, moves, observables; steps, every = 5)
    measure!(s, moves, (); steps = 10)
    # the rule reads the move counters, which exist whatever the samples of the observables
    measure!(s, moves, observables, Until(o -> attempts(first(moves)) > 0; chunk = 100, min_steps = 100); steps = 300, every = 5)
    for o in observables
        observe!(o, s)
        hasmethod(estimate, Tuple{typeof(o)}) && read_out(estimate, o)
        hasmethod(distribution, Tuple{typeof(o)}) && read_out(distribution, o)
        hasmethod(natural_orbital, Tuple{typeof(o)}) && read_out(natural_orbital, o)
    end
    for m in moves
        move_size(m), acceptance_rate(m), attempts(m)
        m isa OpenClose && sector_weight(m)
    end
    nparticles(s), nslices(s), timestep(s), rng_seed(s), sector(s), positions(s), permutation(s), worm_gap(s)
    check_invariants(s)
    for m in moves
        is_applicable(m, Sector.Z), is_applicable(m, Sector.G)
    end
    if any(m -> m isa OpenClose, moves)
        to_sector!(s, moves, Sector.G)
        worm_head(s), worm_tail(s), worm_gap(s)
        to_sector!(s, moves, Sector.Z; max_steps = 100_000_000)
    end
    return nothing
end

for build in WORKLOADS
    exercise(build(; seed = 1)...)
end

# Every observable the system accepts with the moves, built with and without its keywords.
function accepted_observables(s, moves)
    builders = (
        ThermodynamicEnergy, VirialEnergy, PermutationCycles, WindingNumber, WindingSuperfluidFraction, RotationalSuperfluidFraction,
        Density, PairDistance, ParticleNumber, Compressibility, s -> WindingNumber(s; wmax = 3), s -> Density(s; nbins = 16), s -> PairDistance(s; nbins = 20),
        s -> PairDistance(s; rmax = 2.0), s -> PairDistance(s; nbins = 20, rmax = 2.0), s -> WindingSuperfluidFraction(s; nbins = 8),
        s -> RotationalSuperfluidFraction(s; nbins = 10), s -> RotationalSuperfluidFraction(s; rmax = 2.0),
        s -> RotationalSuperfluidFraction(s; nbins = 10, rmax = 2.0),
        s -> GreensFunction(s, moves), s -> GreensFunction(s, moves; nmax = 2), s -> GreensFunction(s, moves; nmax = 2, regrowths = 0),
        s -> GreensFunction(s, moves, MomentumGrid(); nmax = 2), s -> GreensFunction(s, moves, MomentumGrid(); nmax = 2, regrowths = 0),
        s -> CondensateFraction(s, moves), s -> OneBodyDensityMatrix(s, moves),
        s -> OneBodyDensityMatrix(s, moves; nbins = 10), s -> OneBodyDensityMatrix(s, moves; rmax = 2.0),
        s -> OneBodyDensityMatrix(s, moves; nbins = 10, rmax = 2.0), s -> OneBodyDensityMatrix(s, moves; regrowths = 0),
        s -> RegionDensityMatrix(s, moves),
        s -> RegionDensityMatrix(s, moves, Cells(4)), s -> RegionDensityMatrix(s, moves, [Shell(zeros(size(positions(s), 1)); rmax = 1.0), Shell(fill(2.0, size(positions(s), 1)); rmax = 1.0)]),
    )
    accepted = Any[]
    for builder in builders
        try
            push!(accepted, builder(s))
        catch e
            e isa ArgumentError || rethrow()
        end
    end
    return Tuple(accepted)
end

# Every combination of potential, interaction and action that `System` accepts, with the
# default move sets. The box of 8 holds four periods of the lattice, six cloud sizes of the
# trap on each side and twice the range of the contact and the pair-potential tables (coarse
# tables of the helium potential, which is a potential like any other here, and of a hard core).
potentials = (NoPotential(), HarmonicTrap(1.0), OpticalLattice(4.0, lattice_angles(1); scale = 0.5))
squared = PairPotentialInteraction(AzizPotential(); rmax = 3.5, ngrid = 12, nangle = 8, nsquare = 4)
cored = PairPotentialInteraction(HardCorePotential(0.3); rmax = 1.5, ngrid = 12, nangle = 8, nsquare = 4)
interactions = (
    NoInteraction(), HarmonicInteraction(0.5), ContactInteraction(1.0; rmax = 1.5, ngrid = 16), LiebLinigerInteraction(2.0), HardRodInteraction(0.3), InverseSquareInteraction(1.0),
    squared, cored,
)
for V in potentials, U in interactions, action in (Primitive(), TakahashiImada()), default in (canonical_moves, worm_moves)
    dim = U isa Union{LiebLinigerInteraction, HardRodInteraction} ? 1 : 2
    s = try
        System(V, U; N = 3, M = 8, β = 2.0, L = 8.0, dim, action, seed = 3)
    catch e
        e isa ArgumentError || rethrow()
        continue
    end
    moves = default(s)
    exercise(s, moves, accepted_observables(s, moves); steps = 1_000)
end

# The grand-canonical ensemble on every combination that `System` accepts, with the worm moves,
# which it needs.
for V in potentials, U in interactions, action in (Primitive(), TakahashiImada())
    dim = U isa Union{LiebLinigerInteraction, HardRodInteraction} ? 1 : 2
    s = try
        System(V, U; N = 2, M = 8, β = 2.0, L = 8.0, dim, action, seed = 3, ensemble = GrandCanonical(0.5; capacity = 4))
    catch e
        e isa ArgumentError || rethrow()
        continue
    end
    moves = worm_moves(s)
    exercise(s, moves, accepted_observables(s, moves); steps = 1_000)
end

# The remaining shapes of the constructors: the time step in place of the bead count, the
# keywords of a system, of the moves and of the interactions.
System(HarmonicTrap(1.0); N = 2, β = 1.0, τ = 0.125, L = 16.0, λ = 0.5, dim = 3, seed = 4, initial_extent = 1.0)
System(NoPotential(); N = 2, M = 8, β = 1.0, L = 4.0, dim = 1)
System(NoPotential(); N = 2, M = 8, β = 1.0, L = 4.0, dim = 1, ensemble = Canonical())
System(NoPotential(); N = 0, M = 8, β = 1.0, L = 4.0, dim = 1, ensemble = GrandCanonical(-1; capacity = 3))
Displace(1.0; weight = 2), Displace(1.0; weight = 2.0), Reshape(4; weight = 2), Permute(4; weight = 2), Permute(4; weight = 2.0)
OpenClose(4), OpenClose(4; sector_weight = 0.3, weight = 2), AdvanceRecede(3; weight = 2), Swap(4; weight = 2)
ContactInteraction(1.0; rmax = 1.0), ContactInteraction(1.0; rmax = 1.0, rtol = 1.0e-6)
OpticalLattice(4.0, [2π, 0.0, -2π], [0.0, 2π, 0.0])

# The extension interface: what a user potential or interaction implements, on the shipped ones.
x, g, H = [0.3, -0.2], zeros(2), zeros(2, 2)
for V in (NoPotential(), HarmonicTrap(1.0), OpticalLattice(4.0, lattice_angles(25)), OpticalLattice(4.0, [2π * k / 3 for k in 0:2]))
    potential(V, x), virial(V, x), is_confining(V), cloud_size(V, 0.5, 1.0), check_dimension(V, 2), periods(V)
    has_gradient(V) && potential_and_gradient!(g, V, x)
    has_hessian(V) && hessian!(H, V, x)
    V isa OpticalLattice && is_inversion_symmetric(V)
end
PIMC.scaled_besseli(1.3, 2.0)
pair_potential(AzizPotential(), 3.0), core_radius(AzizPotential())
pair_potential(HardCorePotential(0.3), 0.5), core_radius(HardCorePotential(0.3))
for U in (
        NoInteraction(), HarmonicInteraction(2.0), prepare_interaction(ContactInteraction(1.0; rmax = 3.0, ngrid = 16), 2, 0.1, 0.5), LiebLinigerInteraction(2.0),
        HardRodInteraction(0.3), prepare_interaction(InverseSquareInteraction(1.0), 2, 0.1, 0.5), prepare_interaction(squared, 2, 0.1, 0.5),
        prepare_interaction(cored, 3, 0.1, 0.5),
    )
    pair_action(U, 0.5, 0.6, 0.02, 0.1, 0.5), pair_action_derivative(U, 0.5, 0.6, 0.02, 0.1, 0.5)
    has_virial(U) && pair_virial(U, 0.5)
    interaction_range(U), is_exact_propagator(U)
    link_geometry(U, [0.3, 0.1], [0.5, -0.2], [-0.2, 0.0], [0.1, 0.1], zeros(2), 4.0)
    link_geometry(U, [0.1, 0.0], [0.4, 0.0], [0.0, 0.0], [-0.3, 0.0], zeros(2), 1.0)   # moving apart past the antipode
end

# The same functions on the arguments a user observable passes: a bead of `positions(s)`,
# and a column of a matrix or of a three-dimensional array of its own.
held = System(HarmonicTrap(1.0); N = 2, M = 8, β = 1.0, L = 16.0, seed = 5)
beads, column = zeros(2, 8, 2), zeros(2, 9)
for V in (NoPotential(), HarmonicTrap(1.0), OpticalLattice(4.0, lattice_angles(1)))
    potential(V, view(positions(held), :, 1, 1))
    for bead in (view(beads, :, 1, 1), view(column, :, 1))
        potential(V, bead), virial(V, bead)
        has_gradient(V) && potential_and_gradient!(g, V, bead)
        has_hessian(V) && hessian!(H, V, bead)
    end
end
for (U, dim) in (
        (NoInteraction(), 2), (HarmonicInteraction(2.0), 2), (ContactInteraction(1.0; rmax = 3.0, ngrid = 16), 2), (LiebLinigerInteraction(2.0), 1),
        (HardRodInteraction(0.3), 1), (InverseSquareInteraction(1.0), 3), (squared, 3), (cored, 3),
    )
    prepared = prepare_interaction(U, dim, 0.1, 0.5)
    prepare_interaction(prepared, dim, 0.1, 0.5)
    interaction_range(U), is_exact_propagator(U), has_virial(U)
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
