using BenchmarkTools: BenchmarkGroup, @benchmarkable

# Scaling / <series> / <parameter>: 1000 sweep steps of trapped bosons as one size grows.
# Particles: N at fixed M = 20, for an infinite-range pair interaction (every pair is
# evaluated) and a finite-range one (pairs beyond the range are pruned). Beads: M at fixed
# N = 4, for the sweep and the energy estimator, whose cost is linear in M.
function scaling_system(U, N, M)
    s = System(HarmonicTrap(1.0), U; N, M, β = 2.0, L = 32.0, seed = 1234, initial_extent = 4.0)
    moves = (Displace(1.0), Reshape(5), Permute(5))
    thermalise!(s, moves; steps = 2_000)
    return s, moves
end

function benchmark_scaling!(SUITE::BenchmarkGroup)
    interactions = (
        ("HarmonicPair", HarmonicPair(1.0)),
        ("ContactInteraction2D", ContactInteraction2D(1.0; rmax = 3.0, ngrid = 32)),
    )
    for (label, U) in interactions, N in (4, 8, 16, 32)
        s, moves = scaling_system(U, N, 20)
        SUITE["Scaling"]["Particles, $label"]["N=$N"] = @benchmarkable measure!($s, $moves, (); steps = 1_000) seconds = 1
    end
    for M in (16, 64, 256)
        s, moves = scaling_system(HarmonicPair(1.0), 4, M)
        E = ThermodynamicEnergy(s)
        SUITE["Scaling"]["Beads, sweep"]["M=$M"] = @benchmarkable measure!($s, $moves, (); steps = 1_000) seconds = 1
        SUITE["Scaling"]["Beads, ThermodynamicEnergy"]["M=$M"] = @benchmarkable observe!($E, $s) seconds = 1
    end
    return SUITE
end
