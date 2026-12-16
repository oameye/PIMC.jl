using BenchmarkTools: BenchmarkGroup, @benchmarkable
using PathIntegralMonteCarlo: potential_and_gradient!, levy_bridge!, torus_log_propagator, potential, pair_action, pair_action_derivative, prepare_interaction
using Random: Xoshiro

# Kernels / <kernel> / <case>: the primitives every move is built from, 1000 calls per sample.
function benchmark_kernels!(SUITE::BenchmarkGroup)
    rng = Xoshiro(1)
    bridge = zeros(2, 32)
    SUITE["Kernels"]["levy_bridge!"]["points=32"] = @benchmarkable levy_bridge!($rng, $bridge, 16.0, 0.1, 0.5) evals = 1000 seconds = 1
    # one segment weight in two dimensions, at the spread cL² = L²/4λt of its images: many
    # images at 0.1, one image except near the cell boundary at 80; a link crosses the box at 0.1
    xs, ys = 2.0 .* (rand(rng, 2, 100) .- 0.5), 2.0 .* (rand(rng, 2, 100) .- 0.5)
    for spread in (0.1, 80.0)
        t = 2.0^2 / (4 * 0.5 * spread)
        SUITE["Kernels"]["torus_log_propagator"]["cL²=$spread, 100 pairs"] =
            @benchmarkable sum(i -> torus_log_propagator(view($xs, :, i), view($ys, :, i), 2.0, 0.5, $t), 1:100) evals = 1000 seconds = 1
    end
    # the ring lattice of the thesis, whose beams come in inversion pairs, and three beams,
    # which do not and take the full sum
    x, g = [0.3, -0.2], zeros(2)
    for (label, V) in (
            ("OpticalLattice, ring lattice n=25", OpticalLattice(4.0, lattice_angles(25); scale = 0.5)),
            ("OpticalLattice, three beams (full sum)", OpticalLattice(4.0, [2π * k / 3 for k in 0:2]; scale = 0.5)),
            ("StandingWaves, eightfold", StandingWaves(4.0, (0:3) .* (π / 4))),
        )
        SUITE["Kernels"]["potential"][label] = @benchmarkable potential($V, $x) evals = 1000 seconds = 1
        SUITE["Kernels"]["potential_and_gradient!"][label] = @benchmarkable potential_and_gradient!($g, $V, $x) evals = 1000 seconds = 1
    end
    # pair actions on one link: the harmonic interaction, the contact table, and the tricubic
    # lookup of a squared table, for helium in kelvin and ångström (radii of 2.4 and 2.6 Å
    # through an angle of 33°) and for a hard core of radius 0.5 (the core test and the
    # image-pair factor beside the lookup)
    contact = prepare_interaction(ContactInteraction(1.0; rmax = 3.0, ngrid = 32), 2, 0.1, 0.5)
    helium = prepare_interaction(PairPotentialInteraction(AzizPotential(); rmax = 3.5, ngrid = 40, nangle = 16, nsquare = 8), 3, 0.025, 6.0596)
    for (label, U, link) in (
            ("HarmonicInteraction", HarmonicInteraction(1.0), (0.5, 0.6, 0.02, 0.1, 0.5)),
            ("ContactPropagator", contact, (0.5, 0.6, 0.02, 0.1, 0.5)),
            ("PairPotentialPropagator", helium, (6.0, 7.0, 2.0, 0.025, 6.0596)),
        )
        SUITE["Kernels"]["pair_action"][label] = @benchmarkable pair_action($U, $link...) evals = 1000 seconds = 1
        SUITE["Kernels"]["pair_action_derivative"][label] = @benchmarkable pair_action_derivative($U, $link...) evals = 1000 seconds = 1
    end
    core = prepare_interaction(PairPotentialInteraction(HardCorePotential(0.5); rmax = 2.0, ngrid = 16, nangle = 8, nsquare = 4), 3, 0.125, 0.5)
    SUITE["Kernels"]["pair_action"]["PairPotentialPropagator, hard core"] =
        @benchmarkable pair_action($core, 0.49, 0.64, 0.04, 0.125, 0.5) evals = 1000 seconds = 1
    # the partial-wave sum of the inverse-square interaction in three dimensions at
    # z = r r′/2σ = 100, about √z = 10 partial waves
    isq = prepare_interaction(InverseSquareInteraction(1.0), 3, 0.125, 0.5)
    SUITE["Kernels"]["pair_action"]["InverseSquarePropagator, d=3, z=100"] =
        @benchmarkable pair_action($isq, 25.0, 25.0, 0.04, 0.125, 0.5) evals = 1000 seconds = 1
    return SUITE
end
