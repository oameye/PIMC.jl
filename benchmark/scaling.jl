# Scaling / <series> / <parameter>: 1000 sweep steps of trapped bosons as one size grows.
# Particles: N at fixed M = 20, for an infinite-range pair interaction (every pair is
# evaluated) and a finite-range one (pairs beyond the range are pruned). Beads: M at fixed
# N = 4, for the sweep and the energy estimator, whose cost is linear in M (its M = 16 point is
# Observables / ThermodynamicEnergy / worm_N4_M16). Particles, WindingNumber: one sample of
# free bosons at M = 4 in a box of two thermal steps, where every link has image weight and
# the winding is a convolution over the N M links.
# Particles at fixed density: one sweep of the default moves, every particle displaced once
# and each window move attempted max(1, M/2) times per displacement (`canonical_moves`), of a
# contact gas in a homogeneous box and of one at filling one on an optical lattice, at N up to
# a few hundred; the box side grows as √N. A move then meets a fixed number of particles
# within the interaction range, so a cost per sweep that grows faster than N is the cost of
# scanning the others.
# Every sample of a chain starts from a copy of the same thermalised configuration, so it runs
# the same trajectory.
function scaling_system(U, N, M)
    s = System(HarmonicTrap(1.0), U; N, M, β = 2.0, L = 32.0, seed = 1234, initial_extent = 4.0)
    moves = (Displace(1.0), Reshape(5), Permute(5))
    thermalise!(s, moves; steps = 2_000)
    return s, moves
end

contact_range() = ContactInteraction(1.0; rmax = 1.5, ngrid = 32)
fixed_density_box(N) = System(NoPotential(), contact_range(); N, M = 20, β = 2.0, L = 2.0 * sqrt(N), seed = 1234)
fixed_density_lattice(N) = System(
    OpticalLattice(4.0, lattice_angles(1); scale = 0.5), contact_range(); N, M = 40, β = 4.0, L = 2.0 * sqrt(N), seed = 1234,
)
sweep_steps(s) = round(Int, nparticles(s) * (1 + 2 * max(1.0, nslices(s) / 2)))

function benchmark_scaling!(SUITE::BenchmarkGroup)
    interactions = (
        ("HarmonicInteraction", HarmonicInteraction(1.0)),
        ("ContactInteraction", ContactInteraction(1.0; rmax = 3.0, ngrid = 32)),
    )
    for (label, U) in interactions, N in (4, 8, 16, 32)
        start = scaling_system(U, N, 20)
        SUITE["Scaling"]["Particles, $label"]["N=$N"] =
            @benchmarkable measure!(x[1], x[2], (); steps = 1_000) setup = (x = deepcopy($start)) evals = 1 seconds = 1
    end
    for N in (16, 64, 256)
        for (label, s) in (("contact box", fixed_density_box(N)), ("contact lattice", fixed_density_lattice(N)))
            moves = canonical_moves(s)
            k = sweep_steps(s)
            thermalise!(s, moves; steps = 20k)
            start = (s, moves)
            SUITE["Scaling"]["Particles at fixed density, $label"]["N=$N"] =
                @benchmarkable measure!(x[1], x[2], (); steps = $k) setup = (x = deepcopy($start)) evals = 1 seconds = 1
        end
    end
    for M in (16, 64, 256)
        start = scaling_system(HarmonicInteraction(1.0), 4, M)
        SUITE["Scaling"]["Beads, sweep"]["M=$M"] =
            @benchmarkable measure!(x[1], x[2], (); steps = 1_000) setup = (x = deepcopy($start)) evals = 1 seconds = 1
        M == 16 && continue
        s = first(start)
        E = ThermodynamicEnergy(s)
        SUITE["Scaling"]["Beads, ThermodynamicEnergy"]["M=$M"] = @benchmarkable observe!($E, $s) seconds = 1
    end
    for N in (16, 64, 256)
        s = System(NoPotential(); N, M = 4, β = 1.0, L = 2.0, seed = 1234)
        thermalise!(s, (Displace(0.5), Reshape(3), Permute(2)); steps = 2_000)
        W = WindingNumber(s)
        SUITE["Scaling"]["Particles, WindingNumber"]["N=$N"] = @benchmarkable observe!($W, $s) seconds = 1
    end
    return SUITE
end
