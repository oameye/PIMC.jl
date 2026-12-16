# Shared workload corpus: benchmarks, JET/inference/allocation checks and the trim entry
# point all read these, so a new public feature gets a workload here. Public API only.
# Each workload returns a seeded system, its move tuple and its measurement tuple; every
# exported potential, interaction, action, move and measurement appears in at least one of them.
using PathIntegralMonteCarlo

function trap_N1_M10(; seed::Integer = 1234)
    s = System(HarmonicTrap(1.0); N = 1, M = 10, β = 1.0, L = 16.0, seed, initial_extent = 2.0)
    return s, (Displace(1.0), Reshape(5)), (ThermodynamicEnergy(s), VirialEnergy(s), Density(s; nbins = 32))
end

function pair_N2_M10(; seed::Integer = 1234)
    s = System(HarmonicTrap(1.0), HarmonicInteraction(2.0); N = 2, M = 10, β = 1.0, L = 16.0, seed, initial_extent = 2.0)
    moves = (Displace(1.0), Reshape(5), Permute(5))
    return s, moves, (ThermodynamicEnergy(s), VirialEnergy(s), CentroidVirialEnergy(s), PairDistance(s; rmax = 4.0), PermutationCycles(s), RotationalSuperfluidFraction(s; rmax = 4.0))
end

function lattice_N16_M100(; seed::Integer = 1234)
    V = OpticalLattice(4.0, lattice_angles(1); scale = 0.5)
    s = System(V; N = 16, M = 100, β = 4.0, L = 8.0, seed)
    return s, (Displace(0.5), Reshape(10), Permute(10)), (
            ThermodynamicEnergy(s), CentroidVirialEnergy(s), Density(s; nbins = 32), PermutationCycles(s), WindingSuperfluidFraction(s), WindingSuperfluidFraction(s, Cells(32)),
        )
end

function contact_N8_M20(; seed::Integer = 1234)
    β, M, λ = 2.0, 20, 0.5
    U = ContactInteraction(1.0; rmax = 3.0, ngrid = 32)
    s = System(HarmonicTrap(1.0), U; N = 8, M, β, L = 16.0, λ, seed, initial_extent = 3.0)
    return s, (Displace(1.0), Reshape(5), Permute(5)), (
            ThermodynamicEnergy(s), VirialEnergy(s), CentroidVirialEnergy(s), PairDistance(s; rmax = 4.0), PermutationCycles(s),
            FreeEnergyDerivative(s; parameter = Parameter.Interaction),
        )
end

# The largest hard core the contact interaction accepts at this time step (a ≈ √(2λτ)/3), in
# a dense trapped gas: proposals overlap often enough that the moves stop evaluating a pair
# sum at its first impossible link.
function hardcore_N16_M20(; seed::Integer = 1234)
    U = ContactInteraction(2.8; rmax = 2.0, ngrid = 32)
    s = System(HarmonicTrap(1.0), U; N = 16, M = 20, β = 2.0, L = 16.0, λ = 0.5, seed, initial_extent = 3.0)
    return s, (Displace(1.0), Reshape(5), Permute(5)), (ThermodynamicEnergy(s), PairDistance(s; rmax = 4.0), PermutationCycles(s))
end

function free_N4_M16(; seed::Integer = 1234)
    s = System(NoPotential(); N = 4, M = 16, β = 1.0, L = 4.0, seed)
    return s, (Displace(0.5), Reshape(5), Permute(5)), (
            ThermodynamicEnergy(s), CentroidVirialEnergy(s), Density(s; nbins = 16), PermutationCycles(s), WindingNumber(s), WindingSuperfluidFraction(s),
            DensityITCF(s; nmax = 2), DensityITCF(s, MomentumGrid(); nmax = 2), StructureFactor(s),
        )
end

# A box of two thermal steps: every link of every configuration has its periodic images
# evaluated, so the energy, the winding and the superfluid fraction take their image
# branches at run time.
function images_N3_M4(; seed::Integer = 1234)
    s = System(NoPotential(); N = 3, M = 4, β = 0.5, L = 2.0, dim = 2, seed)
    return s, (Displace(0.5), Reshape(3), Permute(2)), (ThermodynamicEnergy(s), PermutationCycles(s), WindingNumber(s; wmax = 3), WindingSuperfluidFraction(s))
end

function worm_N4_M16(; seed::Integer = 1234)
    s = System(HarmonicTrap(1.0), HarmonicInteraction(1.0); N = 4, M = 16, β = 2.0, L = 16.0, seed, initial_extent = 2.0)
    moves = (Displace(1.0), Reshape(5), OpenClose(8; sector_weight = 0.03), AdvanceRecede(4), Swap(6))
    return s, moves, (
            ThermodynamicEnergy(s), PairDistance(s; rmax = 4.0), PermutationCycles(s), GreensFunction(s, moves),
            OneBodyDensityMatrix(s, moves; nbins = 16, rmax = 4.0),
            RegionDensityMatrix(s, moves, [Shell([-1.5, 0.0]; rmax = 1.0), Shell([1.5, 0.0]; rmax = 1.0), Shell([0.0, 0.0]; rmin = 2.6, rmax = 3.5)]),
        )
end

# Free bosons on a torus with the worm moves: every G-sector estimator applies, the
# condensate fraction, the Green's function at non-zero momenta on shells and on the grid,
# and the density matrix on a grid of cells included.
function worm_free_N4_M8(; seed::Integer = 1234)
    s = System(NoPotential(); N = 4, M = 8, β = 0.5, L = 3.0, dim = 2, seed)
    moves = (Displace(1.0), Reshape(4), OpenClose(7; sector_weight = 0.3), AdvanceRecede(3), Swap(4))
    return s, moves, (
            ThermodynamicEnergy(s), PermutationCycles(s), GreensFunction(s, moves; nmax = 2), GreensFunction(s, moves, MomentumGrid(); nmax = 2),
            OneBodyDensityMatrix(s, moves; nbins = 16), CondensateFraction(s, moves), RegionDensityMatrix(s, moves, Cells(6)),
            StructureFactor(s, MomentumGrid(); nmax = 2),
        )
end

function oscillator_N1_M8(; seed::Integer = 1234)
    s = System(HarmonicTrap(1.0); N = 1, M = 8, β = 1.0, L = 3.0, dim = 3, seed)
    moves = (Displace(0.5), Reshape(3), OpenClose(7; sector_weight = 0.3), AdvanceRecede(2), Swap(2))
    return s, moves, (ThermodynamicEnergy(s), RegionDensityMatrix(s, moves, OscillatorBasis(; length = 1.0, nmax = 1)))
end

# Worm moves on a hard-core gas with a finite range: open links next to pruned pairs.
function worm_contact_N4_M12(; seed::Integer = 1234)
    U = ContactInteraction(1.0; rmax = 1.5, ngrid = 32)
    s = System(HarmonicTrap(1.0), U; N = 4, M = 12, β = 1.5, L = 16.0, seed, initial_extent = 2.0)
    moves = (Displace(1.0), Reshape(4), OpenClose(6; sector_weight = 0.03), AdvanceRecede(3), Swap(4))
    return s, moves, (ThermodynamicEnergy(s), PairDistance(s; rmax = 4.0), PermutationCycles(s))
end

# The setup a user writes first: a time step instead of a bead count, the default start and
# the default move set.
function defaults_N3_M12(; seed::Integer = 1234)
    s = System(HarmonicTrap(1.0), HarmonicInteraction(0.5); N = 3, β = 1.5, τ = 0.125, L = 16.0, seed)
    return s, canonical_moves(s), (ThermodynamicEnergy(s), VirialEnergy(s), PermutationCycles(s))
end

# The lattice of lattice_N16_M100 at the same temperature with the Takahashi-Imada action,
# which needs a quarter of the beads; the density and the local superfluid fraction read the
# shifted beads.
function takahashi_lattice_N16_M25(; seed::Integer = 1234)
    V = OpticalLattice(4.0, lattice_angles(1); scale = 0.5)
    s = System(V; N = 16, M = 25, β = 4.0, L = 8.0, action = TakahashiImada(), seed)
    moves = (Displace(0.5), Reshape(5), Permute(5))
    return s, moves, (ThermodynamicEnergy(s), CentroidVirialEnergy(s), Density(s; nbins = 32), PermutationCycles(s), WindingSuperfluidFraction(s, Cells(32)))
end

# The production system of the thesis (arXiv:2406.03959, Ch. 5): contact-interacting bosons
# (g = 2) in the ring lattice of field norm 25 at V₀ = 4 recoil energies, under the
# Takahashi-Imada action with the default worm moves, in a box of three lattice periods at
# about the thesis density. Every bead feels the lattice gradient, and the pair sum is pruned
# at the range of the contact table.
function ring_lattice_N20_M40(; seed::Integer = 1234)
    U = ContactInteraction(2.0; rmax = 1.0, ngrid = 64)
    s = System(OpticalLattice(-4.0, lattice_angles(25)), U; N = 20, M = 40, β = 5.0, L = 15.0, λ = 1 / π^2, action = TakahashiImada(), seed)
    return s, worm_moves(s), (ThermodynamicEnergy(s), Density(s; nbins = 32), PermutationCycles(s), WindingSuperfluidFraction(s))
end

# The rational approximant 5/7 of the eightfold quasicrystal of incoherent standing waves
# (docs/architecture/decisions/0065-quasicrystal-in-a-rational-approximant.md) in its box of
# 7 spacings, in the units of the quasicrystal (spacing 1, λ = 1/π², recoil energy 1), under
# the Takahashi-Imada action, which evaluates the gradient of the waves.
function quasicrystal_N4_M8(; seed::Integer = 1234)
    V = StandingWaves([2.5 => [π, 0], 2.5 => [0, π], 2.5 => π * 5 / 7 .* [1, 1], 2.5 => π * 5 / 7 .* [1, -1]])
    s = System(V; N = 4, M = 8, β = 2.0, L = 7.0, λ = 1 / π^2, action = TakahashiImada(), seed)
    moves = (Displace(0.5), Reshape(4), Permute(4))
    return s, moves, (ThermodynamicEnergy(s), Density(s; nbins = 14), WindingSuperfluidFraction(s))
end

# The Takahashi-Imada action in a trap with a pair propagator and the worm moves.
function takahashi_worm_contact_N4_M8(; seed::Integer = 1234)
    U = ContactInteraction(1.0; rmax = 1.5, ngrid = 32)
    s = System(HarmonicTrap(1.0), U; N = 4, M = 8, β = 1.5, L = 16.0, action = TakahashiImada(), seed, initial_extent = 2.0)
    moves = (Displace(1.0), Reshape(4), OpenClose(7; sector_weight = 0.03), AdvanceRecede(3), Swap(4))
    return s, moves, (ThermodynamicEnergy(s), PairDistance(s; rmax = 4.0), PermutationCycles(s))
end

# The Takahashi-Imada action in a trap with every estimator it supports, the virial energy
# with its Hessian term included.
function takahashi_trap_N2_M8(; seed::Integer = 1234)
    s = System(HarmonicTrap(1.0); N = 2, M = 8, β = 2.0, L = 16.0, action = TakahashiImada(), seed, initial_extent = 2.0)
    moves = (Displace(1.0), Reshape(4), Permute(4))
    return s, moves, (ThermodynamicEnergy(s), VirialEnergy(s), CentroidVirialEnergy(s), Density(s; nbins = 32), PairDistance(s; rmax = 4.0), PermutationCycles(s))
end

# The Chin action in a trap with the estimators it supports: the potential and gradient weights
# alternate between the odd and the even slices, and the virial energy takes its Hessian term.
function chin_trap_N2_M8(; seed::Integer = 1234)
    s = System(HarmonicTrap(1.0); N = 2, M = 8, β = 2.0, L = 16.0, action = Chin(; α = 0.3), seed, initial_extent = 2.0)
    moves = (Displace(1.0), Reshape(4), Permute(4))
    return s, moves, (ThermodynamicEnergy(s), VirialEnergy(s), PermutationCycles(s))
end

# The Chin action with a pair propagator: only the external potential is corrected.
function chin_contact_N4_M8(; seed::Integer = 1234)
    U = ContactInteraction(1.0; rmax = 1.5, ngrid = 32)
    s = System(HarmonicTrap(1.0), U; N = 4, M = 8, β = 1.5, L = 16.0, action = Chin(; α = 0.6), seed, initial_extent = 2.0)
    moves = (Displace(1.0), Reshape(4), Permute(4))
    return s, moves, (ThermodynamicEnergy(s), PermutationCycles(s))
end

# The Chin action with a primitive pair potential and worm moves: alternating slice weights
# on both the pair potential and the squared total force.
function chin_worm_pair_N3_M8(; seed::Integer = 1234)
    s = System(HarmonicTrap(1.0), HarmonicInteraction(1.0); N = 3, M = 8, β = 2.0, L = 16.0, action = Chin(; α = 0.3), seed, initial_extent = 2.0)
    moves = (Displace(1.0), Reshape(4), OpenClose(4; sector_weight = 0.3), AdvanceRecede(3), Swap(4))
    return s, moves, (ThermodynamicEnergy(s), VirialEnergy(s), Density(s; nbins = 16), PairDistance(s; rmax = 4.0), PermutationCycles(s), RotationalSuperfluidFraction(s; rmax = 4.0))
end

# The Chin action in the grand-canonical ensemble with a pair potential and G-sector estimators.
function chin_grand_canonical_pair_N2_M8(; seed::Integer = 1234)
    s = System(
        HarmonicTrap(1.0), HarmonicInteraction(1.0); N = 2, M = 8, β = 2.0, L = 16.0, action = Chin(; α = 0.3), seed, initial_extent = 2.0,
        ensemble = GrandCanonical(1.0; capacity = 6),
    )
    moves = (Displace(1.0), Reshape(4), OpenClose(5; sector_weight = 0.3), AdvanceRecede(3), Swap(4))
    return s, moves, (
            ThermodynamicEnergy(s), Density(s; nbins = 16), ParticleNumber(s), Compressibility(s), PairDistance(s; rmax = 4.0), PermutationCycles(s),
            GreensFunction(s, moves), OneBodyDensityMatrix(s, moves; nbins = 16), StructureFactor(s),
        )
end

# The Takahashi-Imada action with a pair potential, where every slice carries the squared
# total force on its particles: three particles, so the force on one has two pair terms.
function takahashi_pair_N3_M8(; seed::Integer = 1234)
    s = System(HarmonicTrap(1.0), HarmonicInteraction(1.0); N = 3, M = 8, β = 2.0, L = 16.0, action = TakahashiImada(), seed, initial_extent = 2.0)
    moves = (Displace(1.0), Reshape(4), Permute(4))
    return s, moves, (
            ThermodynamicEnergy(s), VirialEnergy(s), CentroidVirialEnergy(s), Density(s; nbins = 32), PairDistance(s; rmax = 4.0), PermutationCycles(s),
            FreeEnergyDerivative(s; parameter = Parameter.Potential),
            ParameterDerivative(s, PairDistance(s; rmax = 4.0); parameter = Parameter.Interaction),
            ParameterDerivative(s, VirialEnergy(s); parameter = Parameter.Interaction),
            ParameterDerivative(s, CentroidVirialEnergy(s); parameter = Parameter.Potential),
        )
end

# The same with the worm moves: beads enter and leave the slices, and with them their forces.
function takahashi_worm_pair_N3_M8(; seed::Integer = 1234)
    s = System(HarmonicTrap(1.0), HarmonicInteraction(1.0); N = 3, M = 8, β = 2.0, L = 16.0, action = TakahashiImada(), seed, initial_extent = 2.0)
    moves = (Displace(1.0), Reshape(4), OpenClose(4; sector_weight = 0.3), AdvanceRecede(3), Swap(4))
    return s, moves, (ThermodynamicEnergy(s), PairDistance(s; rmax = 4.0), PermutationCycles(s))
end

# The same in the grand-canonical ensemble: Insert, Remove and the whole-worldline steps add
# and delete the beads of every slice, and the end regrowth of the Green's function and the
# one-body density matrix weighs a candidate end with the forces of its slice.
function takahashi_grand_canonical_pair_N2_M8(; seed::Integer = 1234)
    s = System(
        HarmonicTrap(1.0), HarmonicInteraction(1.0); N = 2, M = 8, β = 2.0, L = 16.0, action = TakahashiImada(), seed, initial_extent = 2.0,
        ensemble = GrandCanonical(1.0; capacity = 6),
    )
    moves = (Displace(1.0), Reshape(4), OpenClose(5; sector_weight = 0.3), AdvanceRecede(3), Swap(4))
    return s, moves, (
            ThermodynamicEnergy(s), Density(s; nbins = 16), ParticleNumber(s), PairDistance(s; rmax = 4.0), PermutationCycles(s),
            GreensFunction(s, moves), DensityITCF(s; nmax = 1), OneBodyDensityMatrix(s, moves; nbins = 16), StructureFactor(s),
        )
end

# The grand-canonical ensemble: OpenClose also inserts and removes worldlines, with a pair
# interaction between them, and N varies up to the capacity; the G-sector estimators and the
# estimators per particle and per pair average over N.
function grand_canonical_N2_M10(; seed::Integer = 1234)
    s = System(
        HarmonicTrap(1.0), HarmonicInteraction(0.5); N = 2, M = 10, β = 1.0, L = 13.0, seed, initial_extent = 2.0,
        ensemble = GrandCanonical(1.0; capacity = 6),
    )
    moves = (Displace(1.0), Reshape(4), OpenClose(5; sector_weight = 0.3), AdvanceRecede(3), Swap(4))
    return s, moves, (
            ThermodynamicEnergy(s), Density(s; nbins = 16), ParticleNumber(s), Compressibility(s), RotationalSuperfluidFraction(s; rmax = 4.0),
            PairDistance(s; rmax = 4.0), PermutationCycles(s), GreensFunction(s, moves), DensityITCF(s; nmax = 1), OneBodyDensityMatrix(s, moves; nbins = 16),
            RegionDensityMatrix(s, moves, Cells(8)),
            FreeEnergyDerivative(s; parameter = Parameter.ChemicalPotential),
            ParameterDerivative(s, ParticleNumber(s); parameter = Parameter.ChemicalPotential),
        )
end

# A dense repulsive cloud in the grand-canonical ensemble, ⟨N⟩ ≈ 12 at μ = 3 in the unit trap
# with the strongest contact coupling inside its validity range, under the default worm
# moves: insertions draw from the Gaussian tail of the trap and pay the pair action of the new
# worldline, and N mostly changes through the whole-worldline steps of AdvanceRecede
# (docs/architecture/decisions/0055-advance-recede-by-a-whole-worldline.md).
function grand_canonical_contact_N4_M10(; seed::Integer = 1234)
    U = ContactInteraction(2.0; rmax = 3.0, ngrid = 32)
    s = System(HarmonicTrap(1.0), U; N = 4, M = 10, β = 1.0, L = 16.0, seed, ensemble = GrandCanonical(3.0; capacity = 64))
    return s, worm_moves(s), (ThermodynamicEnergy(s), ParticleNumber(s), Compressibility(s))
end

# Bosons in an optical lattice of two periods per side in the grand-canonical ensemble: the
# winding superfluid fraction (about 0.7, limited by tunnelling between the wells) and its
# local profile, which the trapped workload above cannot take. The bosons do not interact,
# so ⟨N⟩ is finite only for a chemical potential below the single-particle ground energy
# (about 0.8): above it P(N + 1)/P(N) stays above one and N sits at any capacity. At
# μ = 0.75, ⟨N⟩ ≈ 3.2 and N runs over 0 to 8; with capacity 8 the chain is at the cap in
# about 5 % of the samples (9 % with capacity 6), so the cap barely shapes P(N). N = 0 holds
# 14 % of the samples, and the energy fluctuates with N: the efficiency benchmark resolves it
# to a looser error than 1 %.
function grand_canonical_lattice_N2_M8(; seed::Integer = 1234)
    V = OpticalLattice(4.0, lattice_angles(1); scale = 0.5)
    s = System(V; N = 2, M = 8, β = 2.0, L = 4.0, seed, ensemble = GrandCanonical(0.75; capacity = 8))
    moves = (Displace(0.5), Reshape(4), OpenClose(7; sector_weight = 0.3), AdvanceRecede(3), Swap(4))
    return s, moves, (
            ThermodynamicEnergy(s), ParticleNumber(s), PermutationCycles(s), WindingNumber(s), WindingSuperfluidFraction(s),
            WindingSuperfluidFraction(s, Cells(16)),
        )
end

# The one-dimensional contact gas on a ring at finite coupling, with the canonical moves, and
# its hard-core limit, hard rods of length 0, with the worm moves: links through contact,
# links past the antipode, and in the hard core links of zero weight that every move must
# reject.
function lieb_liniger_N4_M16(; seed::Integer = 1234)
    s = System(NoPotential(), LiebLinigerInteraction(4.0); N = 4, M = 16, β = 1.0, L = 6.0, dim = 1, seed)
    return s, (Displace(0.5), Reshape(5), Permute(5)), (
            ThermodynamicEnergy(s), PairDistance(s), PermutationCycles(s), WindingNumber(s),
            FreeEnergyDerivative(s; parameter = Parameter.Interaction),
            ParameterDerivative(s, ThermodynamicEnergy(s); parameter = Parameter.Interaction),
        )
end

function tonks_N4_M16(; seed::Integer = 1234)
    s = System(NoPotential(), HardRodInteraction(0); N = 4, M = 16, β = 1.0, L = 6.0, dim = 1, seed)
    moves = (Displace(0.5), Reshape(5), OpenClose(6; sector_weight = 0.1), AdvanceRecede(3), Swap(4))
    return s, moves, (ThermodynamicEnergy(s), PairDistance(s), PermutationCycles(s))
end

# Hard rods of length 0.8 on a ring, with the canonical moves: beads proposed inside a core
# of finite length and rods that would pass, both of zero weight.
function hard_rods_N4_M16(; seed::Integer = 1234)
    s = System(NoPotential(), HardRodInteraction(0.8); N = 4, M = 16, β = 1.0, L = 6.0, dim = 1, seed)
    return s, (Displace(0.5), Reshape(5), Permute(5)), (ThermodynamicEnergy(s), PairDistance(s), PermutationCycles(s), WindingNumber(s))
end

# The inverse-square interaction: Calogero particles in a one-dimensional trap, which cannot
# cross, with the worm moves, and a three-dimensional trapped gas, whose pair action sums
# partial waves of both signs, with the canonical moves.
function calogero_N4_M16(; seed::Integer = 1234)
    s = System(HarmonicTrap(1.0), InverseSquareInteraction(2.0); N = 4, M = 16, β = 1.0, L = 16.0, λ = 0.5, dim = 1, seed, initial_extent = 2.0)
    moves = (Displace(0.5), Reshape(5), OpenClose(6; sector_weight = 0.1), AdvanceRecede(3), Swap(4))
    return s, moves, (ThermodynamicEnergy(s), PairDistance(s; rmax = 4.0), PermutationCycles(s))
end

function inverse_square_N3_M8(; seed::Integer = 1234)
    s = System(HarmonicTrap(1.0), InverseSquareInteraction(1.0); N = 3, M = 8, β = 1.0, L = 13.0, λ = 0.5, dim = 3, seed, initial_extent = 1.5)
    return s, (Displace(0.5), Reshape(4), Permute(4)), (ThermodynamicEnergy(s), VirialEnergy(s), PairDistance(s; rmax = 4.0), PermutationCycles(s))
end

# Helium in three dimensions, in kelvin and ångström, with the pair action of the Aziz
# potential squared and tabulated when the system is built (a coarse table, so that the
# setup stays short): partial-wave tables, the tricubic lookup and pruning at the range,
# under the canonical moves and the worm moves together, so that every move reads the table.
function helium_N4_M20(; seed::Integer = 1234)
    U = PairPotentialInteraction(AzizPotential(); rmax = 3.5, ngrid = 40, nangle = 16, nsquare = 8)
    s = System(NoPotential(), U; N = 4, M = 20, β = 0.5, L = 7.2, dim = 3, λ = 6.0596, seed)
    moves = (Displace(0.5), Reshape(5), Permute(5), OpenClose(6; sector_weight = 0.1), AdvanceRecede(3), Swap(4))
    return s, moves, (ThermodynamicEnergy(s), PairDistance(s), PermutationCycles(s))
end

# Bulk helium in a periodic box at n = 0.02198 Å⁻³, in the primitive approximation of the Aziz
# potential cut at L/2 (bead terms: each bead pair of the pair sums is evaluated once), under
# the worm moves, with a sector weight at which the sector of a system of this size settles.
function helium_primitive_N64_M50(; seed::Integer = 1234)
    N, n = 64, 0.02198
    L = (N / n)^(1 / 3)
    U = PrimitivePairInteraction(AzizPotential(); rmax = L / 2)
    s = System(NoPotential(), U; N, M = 50, β = 0.5, L, dim = 3, λ = 6.0596, seed)
    moves = (Displace(0.5), Reshape(5), Permute(5), OpenClose(6; sector_weight = 1.5), AdvanceRecede(3), Swap(4))
    return s, moves, (ThermodynamicEnergy(s), PairDistance(s), PermutationCycles(s))
end

# Hard spheres in a three-dimensional trap on the squared table of a hard core, with the worm
# moves: worldlines started straight beside the cores, links into a core that every move must
# reject, and open links beside spheres.
function hard_spheres_N8_M12(; seed::Integer = 1234)
    U = PairPotentialInteraction(HardCorePotential(0.5); rmax = 2.0, ngrid = 16, nangle = 8, nsquare = 4)
    s = System(HarmonicTrap(1.0), U; N = 8, M = 12, β = 1.5, L = 16.0, dim = 3, seed, initial_extent = 2.0)
    moves = (Displace(1.0), Reshape(4), Permute(4), OpenClose(6; sector_weight = 0.03), AdvanceRecede(3), Swap(4))
    return s, moves, (ThermodynamicEnergy(s), PairDistance(s; rmax = 4.0), PermutationCycles(s))
end

function scaled_pair_N2_M10(; seed::Integer = 1234)
    s = System(HarmonicTrap(1.0), ScaledInteraction(HarmonicInteraction(2.0), 0.5); N = 2, M = 10, β = 1.0, L = 16.0, seed, initial_extent = 2.0)
    moves = (Displace(1.0), MultiTryDisplace(1.0; trials = 4), Reshape(5), Permute(5))
    return s, moves, (ThermodynamicEnergy(s), PairDistance(s; rmax = 4.0), PairCorrelation(s; nbins = 16, rmax = 4.0), PermutationCycles(s))
end

function event_chain_N3_M8(; seed::Integer = 1234)
    s = System(NoPotential(), HarmonicInteraction(1.0); N = 3, M = 8, β = 1.0, L = 8.0, seed)
    moves = (EventChainDisplace(1.0), Reshape(4), Permute(4))
    return s, moves, (ThermodynamicEnergy(s), PairDistance(s; rmax = 4.0), PermutationCycles(s))
end

# Three-dimensional Coulomb bosons with Ewald summation in a cubic periodic box.
function ewald_coulomb_N4_M8(; seed::Integer = 1234)
    U = EwaldCoulombInteraction(1.0; tol = 1.0e-8)
    s = System(NoPotential(), U; N = 4, M = 8, β = 1.0, L = 6.0, dim = 3, seed)
    moves = (Displace(0.8), Reshape(4), Permute(4))
    return s, moves, (
            ThermodynamicEnergy(s), CentroidVirialEnergy(s), PermutationCycles(s),
            FreeEnergyDerivative(s; parameter = Parameter.Interaction),
            ParameterDerivative(s, CentroidVirialEnergy(s); parameter = Parameter.Interaction),
        )
end

# Three-dimensional aligned dipolar bosons with Ewald summation and a repulsive core.
function ewald_dipolar_N4_M8(; seed::Integer = 1234)
    U = EwaldDipolarInteraction(0.5; rcore = 0.4, tol = 1.0e-8)
    s = System(NoPotential(), U; N = 4, M = 8, β = 1.0, L = 6.0, dim = 3, seed)
    moves = (Displace(0.8), Reshape(4), Permute(4))
    return s, moves, (ThermodynamicEnergy(s), PermutationCycles(s))
end

# Every interaction the package exports, in each dimension where its pair action takes its own
# branch: the trim trace prepares one per prepared type and covers it pairwise with the other
# factors of a system (test/trim/public_calls.jl),
# the extension contract checks them (test/system/interface.jl) and the allocation gate proves
# their pair action allocation-free (test/quality/allocations.jl). A new interaction enters
# here. The tables are coarse, so that preparing them stays short.
const INTERACTIONS = let
    helium = PairPotentialInteraction(AzizPotential(); rmax = 3.5, ngrid = 12, nangle = 8, nsquare = 4)
    helium_sf = PairPotentialInteraction(AzizPotential(); rmax = 3.5, ngrid = 12, nangle = 8, nsquare = 4, cutoff = CutoffMode.ShiftedForce)
    core = PairPotentialInteraction(HardCorePotential(0.3); rmax = 1.5, ngrid = 12, nangle = 8, nsquare = 4)
    primitive = PrimitivePairInteraction(AzizPotential(); rmax = 3.5)
    primitive_sf = PrimitivePairInteraction(AzizPotential(); rmax = 3.5, cutoff = CutoffMode.ShiftedForce)
    r_tab = collect(range(0.0, 4.0; length = 65))
    tab = TabulatedPairPotential(r_tab, [PathIntegralMonteCarlo.pair_potential(AzizPotential(), r) for r in r_tab])
    tab_prim_sf = PrimitivePairInteraction(tab; rmax = 3.5, cutoff = CutoffMode.ShiftedForce)
    (
        (NoInteraction(), 2), (HarmonicInteraction(0.5), 2), (ContactInteraction(1.0; rmax = 1.5, ngrid = 16), 2),
        (LiebLinigerInteraction(2.0), 1), (HardRodInteraction(0), 1), (HardRodInteraction(0.3), 1),
        (InverseSquareInteraction(1.0), 1), (InverseSquareInteraction(1.0), 2), (InverseSquareInteraction(1.0), 3),
        (helium, 2), (helium, 3), (helium_sf, 3), (core, 1), (core, 2), (core, 3),
        (primitive, 2), (primitive, 3), (primitive_sf, 3), (tab_prim_sf, 3),
        (EwaldCoulombInteraction(1.0; tol = 1.0e-8), 3),
        (EwaldDipolarInteraction(0.5; rcore = 0.3, tol = 1.0e-8), 3),
        (EwaldDipolarInteraction(0.5; tol = 1.0e-8), 3),
        (ScaledInteraction(HarmonicInteraction(0.5), 0.5), 2), (ScaledInteraction(LiebLinigerInteraction(2.0), 0.5), 1),
    )
end

const WORKLOADS = (;
    trap_N1_M10, pair_N2_M10, lattice_N16_M100, contact_N8_M20, hardcore_N16_M20, free_N4_M16, images_N3_M4, worm_N4_M16, worm_free_N4_M8, worm_contact_N4_M12,
    defaults_N3_M12, takahashi_lattice_N16_M25, quasicrystal_N4_M8, takahashi_worm_contact_N4_M8, takahashi_trap_N2_M8, grand_canonical_N2_M10,
    grand_canonical_lattice_N2_M8, lieb_liniger_N4_M16, tonks_N4_M16, hard_rods_N4_M16, calogero_N4_M16, inverse_square_N3_M8,
    helium_N4_M20, helium_primitive_N64_M50, hard_spheres_N8_M12, ring_lattice_N20_M40, grand_canonical_contact_N4_M10,
    chin_trap_N2_M8, chin_contact_N4_M8, chin_worm_pair_N3_M8, chin_grand_canonical_pair_N2_M8, takahashi_pair_N3_M8, takahashi_worm_pair_N3_M8, takahashi_grand_canonical_pair_N2_M8, oscillator_N1_M8,
    scaled_pair_N2_M10, event_chain_N3_M8, ewald_coulomb_N4_M8, ewald_dipolar_N4_M8,
)

"""A workload after `steps` thermalisation steps."""
function thermalised(build; seed::Integer = 1234, steps::Integer = 20_000)
    s, moves, measurements = build(; seed)
    thermalise!(s, moves; steps)
    return s, moves, measurements
end

"""The sector in which `move` can run alone: Z, unless it acts on an open worm only."""
lone_sector(move) = PathIntegralMonteCarlo.is_applicable(move, Sector.Z) ? Sector.Z : Sector.G
