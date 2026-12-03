using BenchmarkTools: BenchmarkGroup, @benchmarkable

# Scaling / <series> / <parameter>: 1000 sweep steps of trapped bosons as one size grows.
# Particles: N at fixed M = 20, for an infinite-range pair interaction (every pair is
# evaluated), a finite-range one (pairs beyond the range are pruned), and the first under the
# Takahashi-Imada action, where a moved bead costs the forces of its whole slice. Beads: M at fixed
# N = 4, for the sweep and the energy estimator, whose cost is linear in M. Particles,
# WindingNumber: one sample of free bosons at M = 4 in a box of two thermal steps, where every
# link has image weight and the winding is a convolution over the N M links.
function scaling_system(U, N, M; action = Primitive())
    s = System(HarmonicTrap(1.0), U; N, M, β = 2.0, L = 32.0, action, seed = 1234, initial_extent = 4.0)
    moves = (Displace(1.0), Reshape(5), Permute(5))
    thermalise!(s, moves; steps = 2_000)
    return s, moves
end

function benchmark_scaling!(SUITE::BenchmarkGroup)
    interactions = (
        ("HarmonicInteraction", HarmonicInteraction(1.0)),
        ("ContactInteraction", ContactInteraction(1.0; rmax = 3.0, ngrid = 32)),
    )
    for (label, U) in interactions, N in (4, 8, 16, 32)
        s, moves = scaling_system(U, N, 20)
        SUITE["Scaling"]["Particles, $label"]["N=$N"] = @benchmarkable measure!($s, $moves, (); steps = 1_000) seconds = 1
    end
    for N in (4, 8, 16, 32)
        s, moves = scaling_system(HarmonicInteraction(1.0), N, 20; action = TakahashiImada())
        SUITE["Scaling"]["Particles, HarmonicInteraction, TakahashiImada"]["N=$N"] = @benchmarkable measure!($s, $moves, (); steps = 1_000) seconds = 1
    end
    for M in (16, 64, 256)
        s, moves = scaling_system(HarmonicInteraction(1.0), 4, M)
        E = ThermodynamicEnergy(s)
        SUITE["Scaling"]["Beads, sweep"]["M=$M"] = @benchmarkable measure!($s, $moves, (); steps = 1_000) seconds = 1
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
