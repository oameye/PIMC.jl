using BenchmarkTools: BenchmarkGroup, @benchmarkable
using PathIntegralMonteCarlo: observe!

# One case per estimator code path: the scenario, the workload, the first of the workload's
# measurements for which `pick` holds, and whether it is timed on a closed configuration or on
# an open worm of gap one. The energy is timed on each pair action it differentiates (contact
# table, Aziz table, inverse-square partial waves) and under the Takahashi-Imada action, also
# with the total force of a pair potential, as is the virial energy (pair Hessians); the density and the local superfluid fraction
# also on the shifted beads of that action, which with the total force of a pair potential are
# shifted by the force of the whole slice (the density on takahashi_pair_N3_M8). The
# estimators of the G sector are timed on a worm of gap one, the only one on which the
# density matrices and the condensate fraction do work, beside interacting worldlines
# (worm_N4_M16: end regrowth through the pair action) and on a momentum grid
# (worm_free_N4_M8).
const OBSERVABLE_CASES = (
    (scenario = "ThermodynamicEnergy", workload = :contact_N8_M20, pick = o -> o isa ThermodynamicEnergy, worm = false),
    (scenario = "ThermodynamicEnergy", workload = :takahashi_lattice_N16_M25, pick = o -> o isa ThermodynamicEnergy, worm = false),
    (scenario = "ThermodynamicEnergy", workload = :takahashi_pair_N3_M8, pick = o -> o isa ThermodynamicEnergy, worm = false),
    (scenario = "ThermodynamicEnergy", workload = :helium_N4_M20, pick = o -> o isa ThermodynamicEnergy, worm = false),
    (scenario = "ThermodynamicEnergy", workload = :inverse_square_N3_M8, pick = o -> o isa ThermodynamicEnergy, worm = false),
    (scenario = "VirialEnergy", workload = :pair_N2_M10, pick = o -> o isa VirialEnergy, worm = false),
    (scenario = "VirialEnergy", workload = :takahashi_trap_N2_M8, pick = o -> o isa VirialEnergy, worm = false),
    (scenario = "VirialEnergy", workload = :takahashi_pair_N3_M8, pick = o -> o isa VirialEnergy, worm = false),
    (scenario = "VirialEnergy", workload = :inverse_square_N3_M8, pick = o -> o isa VirialEnergy, worm = false),
    (scenario = "CentroidVirialEnergy", workload = :lattice_N16_M100, pick = o -> o isa CentroidVirialEnergy, worm = false),
    (scenario = "CentroidVirialEnergy", workload = :takahashi_lattice_N16_M25, pick = o -> o isa CentroidVirialEnergy, worm = false),
    (scenario = "CentroidVirialEnergy", workload = :pair_N2_M10, pick = o -> o isa CentroidVirialEnergy, worm = false),
    (scenario = "CentroidVirialEnergy", workload = :takahashi_pair_N3_M8, pick = o -> o isa CentroidVirialEnergy, worm = false),
    (scenario = "Density", workload = :lattice_N16_M100, pick = o -> o isa Density, worm = false),
    (scenario = "Density", workload = :takahashi_lattice_N16_M25, pick = o -> o isa Density, worm = false),
    (scenario = "Density", workload = :takahashi_pair_N3_M8, pick = o -> o isa Density, worm = false),
    (scenario = "PairDistance", workload = :contact_N8_M20, pick = o -> o isa PairDistance, worm = false),
    (scenario = "PermutationCycles", workload = :lattice_N16_M100, pick = o -> o isa PermutationCycles, worm = false),
    (scenario = "RotationalSuperfluidFraction", workload = :pair_N2_M10, pick = o -> o isa RotationalSuperfluidFraction, worm = false),
    # lattice_N16_M100 lists the global fraction first, takahashi_lattice_N16_M25 has the local profile only
    (scenario = "WindingSuperfluidFraction", workload = :lattice_N16_M100, pick = o -> o isa WindingSuperfluidFraction, worm = false),
    (scenario = "WindingSuperfluidFraction, local profile", workload = :takahashi_lattice_N16_M25, pick = o -> o isa WindingSuperfluidFraction, worm = false),
    (scenario = "ParticleNumber", workload = :grand_canonical_N2_M10, pick = o -> o isa ParticleNumber, worm = false),
    (scenario = "Compressibility", workload = :grand_canonical_N2_M10, pick = o -> o isa Compressibility, worm = false),
    (scenario = "GreensFunction", workload = :worm_N4_M16, pick = o -> o isa GreensFunction, worm = true),
    (scenario = "GreensFunction, momentum grid", workload = :worm_free_N4_M8, pick = o -> o isa GreensFunction{MomentumGrid}, worm = true),
    (scenario = "OneBodyDensityMatrix", workload = :worm_N4_M16, pick = o -> o isa OneBodyDensityMatrix, worm = true),
    (scenario = "RegionDensityMatrix", workload = :worm_N4_M16, pick = o -> o isa RegionDensityMatrix, worm = true),
    (scenario = "RegionDensityMatrix, cells", workload = :worm_free_N4_M8, pick = o -> o isa RegionDensityMatrix, worm = true),
    (scenario = "RegionDensityMatrix, oscillator basis", workload = :oscillator_N1_M8, pick = o -> o isa RegionDensityMatrix, worm = true),
    (scenario = "StructureFactor", workload = :free_N4_M16, pick = o -> o isa StructureFactor, worm = false),
    (scenario = "CondensateFraction", workload = :worm_free_N4_M8, pick = o -> o isa CondensateFraction, worm = true),
)

# The chain of a start stepped on, one step at a time, until it holds an open worm of gap one.
# The chain is seeded, so the worm is the same on every run.
function gap_one_worm!(s, moves)
    for _ in 1:10_000_000
        sector(s) == Sector.G && worm_gap(s) == 1 && return s
        measure!(s, moves, (); steps = 1)
    end
    return error("no worm of gap one within 10⁷ steps")
end

# Observables / <scenario> / <workload>: one sample of one fixed configuration, the closed
# start of the workload or the worm of gap one drawn from it, whatever the order in which the
# suite runs, so the minimum time is a property of the code alone.
# Observables / WindingNumber / free bosons, N=256: the winding number of free bosons at M = 4
# in a box of two thermal steps, where every link has image weight and the winding is a
# convolution over the N M links.
function benchmark_observables!(SUITE::BenchmarkGroup, starts)
    for (; scenario, workload, pick, worm) in OBSERVABLE_CASES
        s, moves, observables = deepcopy(starts[workload])
        worm && gap_one_worm!(s, moves)
        o = observables[findfirst(pick, observables)]
        SUITE["Observables"][scenario][string(workload)] = @benchmarkable observe!($o, $s) evals = 100 seconds = 1
    end
    s = System(NoPotential(); N = 256, M = 4, β = 1.0, L = 2.0, seed = 1234)
    thermalise!(s, (Displace(0.5), Reshape(3), Permute(2)); steps = 2_000)
    W = WindingNumber(s)
    SUITE["Observables"]["WindingNumber"]["free bosons, N=256"] = @benchmarkable observe!($W, $s) evals = 100 seconds = 1
    return SUITE
end
