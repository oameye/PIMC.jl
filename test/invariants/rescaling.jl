# Invariance under a change of units. Measuring lengths in units s times smaller multiplies
# every length by s; the Hamiltonian is the same when λ = ħ²/2m, a length squared times an
# energy, is multiplied by s² and the potentials are rewritten in the new unit. Measuring
# energies in units c times smaller multiplies λ and every potential by c and divides β by c.
# The package has no unit of its own, so the energies must come out the same (times c).
#
# For s and c a power of two the statement is exact: every length is doubled without
# rounding, every action is unchanged to the last bit, and the chain makes the same
# decisions, so the configurations are compared bit for bit. For any other factor rounding
# differs and a decision may fall the other way, so only the estimates are compared, within
# their errors, with the exact values in the natural units.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))

# Systems in the units (s, c): lengths times s, energies times c.
trapped(s, c; N = 3, seed) = System(
    HarmonicTrap(c / s^2), HarmonicInteraction(0.5 * c / s^2);
    N, M = 12, β = 1.0 / c, L = 16.0 * s, λ = 0.5 * c * s^2, seed,
)
free(s, c; seed) = System(NoPotential(); N = 3, M = 12, β = 1.0 / c, L = 3.0 * s, λ = 0.5 * c * s^2, seed)
lattice(s, c; seed) = System(
    OpticalLattice(-4.0 * c, lattice_angles(1); scale = 1 / s);
    N = 3, M = 12, β = 2.0 / c, L = 2.0 * s, λ = c * s^2 / π^2, seed,
)

function run!(s, moves)
    observables = (ThermodynamicEnergy(s), PairDistance(s), PermutationCycles(s))
    thermalise!(s, moves; steps = 5_000)
    measure!(s, moves, observables; steps = 100_000, every = 10)
    return observables
end

@testset "Units a power of two apart give the same chain: $name, $set moves, lengths × $s, energies × $c" for
    (name, build) in (("trap with a pair interaction", trapped), ("free torus", free), ("optical lattice", lattice)),
        (set, moves) in (("canonical", canonical_moves), ("worm", worm_moves)),
        (s, c) in ((2.0, 1.0), (0.25, 1.0), (1.0, 2.0), (4.0, 0.5))

    a, b = build(1.0, 1.0; seed = 7), build(s, c; seed = 7)
    moves_a, moves_b = moves(a), moves(b)
    (Ea, Ga, Ca), (Eb, Gb, Cb) = run!(a, moves_a), run!(b, moves_b)
    @test positions(b) == s .* positions(a)
    @test sector(b) == sector(a)
    @test map(attempts, moves_b) == map(attempts, moves_a)
    @test map(acceptance_rate, moves_b) == map(acceptance_rate, moves_a)
    @test estimate(Cb) == estimate(Ca)
    # sums of rounded terms: equal up to the rounding of the estimator, not of the chain
    @test estimate(Eb).mean ≈ c * estimate(Ea).mean rtol = 1.0e-10
    @test estimate(Eb).error ≈ c * estimate(Ea).error rtol = 1.0e-8
    @test estimate(Gb).mean ≈ s^2 * estimate(Ga).mean rtol = 1.0e-10
end

@testset "Units a factor $s in length and $c in energy apart give the same energy, $set moves" for
    (set, moves) in (("canonical", canonical_moves), ("worm", worm_moves)), (s, c, seed) in ((3.0, 1.0, 11), (0.7, 1.9, 12))

    # At this length the error of the energy is 0.026 to 0.042 (canonical, worm), so a unit
    # conversion that is off by 10 % moves it by 10 to 16 errors.
    κ, β, M = 0.5, 1.0, 12
    system = trapped(s, c; N = 2, seed)
    E, G, C = (ThermodynamicEnergy(system), PairDistance(system), PermutationCycles(system))
    set_moves = moves(system)
    thermalise!(system, set_moves; steps = 20_000)
    measure!(system, set_moves, (E, G, C); steps = 1_000_000, every = 10)
    scaled(est, factor) = (; mean = est.mean / factor, error = est.error / factor, est.effective_samples)
    @info "unit rescaling, $set moves, lengths × $s, energies × $c" energy = scaled(estimate(E), c) exact = exact_energy_2(β, M, 2; κ, bosons = true)
    @test agrees(scaled(estimate(E), c), exact_energy_2(β, M, 2; κ, bosons = true))
    @test agrees(scaled(estimate(G), s^2), exact_pair_r2(β, M, 2; κ, bosons = true))
    @test agrees(estimate(C), exchange_probability(β, M, 2, κ))
end
