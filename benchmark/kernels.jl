using BenchmarkTools: BenchmarkGroup, @benchmarkable
using PIMC: potential_and_gradient!, levy_bridge!, potential, pair_action, pair_action_derivative, prepare_interaction
using Random: Xoshiro

# Kernels / <kernel> / <case>: the primitives every move is built from.
function benchmark_kernels!(SUITE::BenchmarkGroup)
    rng = Xoshiro(1)
    for npoints in (8, 32, 128)
        bridge = zeros(2, npoints)
        SUITE["Kernels"]["levy_bridge!"]["points=$npoints"] =
            @benchmarkable levy_bridge!($rng, $bridge, 16.0, 0.1, 0.5) seconds = 1
    end
    x, g = [0.3, -0.2], zeros(2)
    for (label, V) in (
            ("HarmonicTrap", HarmonicTrap(1.0)),
            ("OpticalLattice", OpticalLattice(4.0, lattice_angles(1); scale = 0.5)),
            ("OpticalLattice, ring lattice n=25", OpticalLattice(4.0, lattice_angles(25); scale = 0.5)),
            ("OpticalLattice, three beams (full sum)", OpticalLattice(4.0, [2π * k / 3 for k in 0:2]; scale = 0.5)),
        )
        SUITE["Kernels"]["potential"][label] = @benchmarkable potential($V, $x) seconds = 1
        SUITE["Kernels"]["potential_and_gradient!"][label] = @benchmarkable potential_and_gradient!($g, $V, $x) seconds = 1
    end
    contact = prepare_interaction(ContactInteraction(1.0; rmax = 3.0, ngrid = 32), 2, 0.1, 0.5)
    for (label, U) in (("HarmonicInteraction", HarmonicInteraction(1.0)), ("ContactPropagator", contact))
        SUITE["Kernels"]["pair_action"][label] = @benchmarkable pair_action($U, 0.5, 0.6, 0.02, 0.1, 0.5) seconds = 1
        SUITE["Kernels"]["pair_action_derivative"][label] =
            @benchmarkable pair_action_derivative($U, 0.5, 0.6, 0.02, 0.1, 0.5) seconds = 1
    end
    return SUITE
end
