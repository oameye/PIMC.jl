using BenchmarkTools: BenchmarkGroup, @benchmarkable

# Scaling / <series> / <parameter>: the cost of a sweep as one size grows.
# Particles at fixed density, contact box: one sweep of the default moves, every particle
# displaced once and each window move attempted max(1, M/2) times per displacement
# (`canonical_moves`), of a contact gas in a homogeneous box at N up to a few hundred; the box
# side grows as √N. A move then meets a fixed number of particles within the interaction
# range, so a cost per sweep that grows faster than N is the cost of scanning the others
# (docs/architecture/decisions/0043-near-lists-not-cell-lists.md).
# Particles, HarmonicInteraction: 1000 steps of trapped bosons at fixed M = 20 with an
# interaction of infinite range, where every pair is evaluated, and the same under the
# Takahashi-Imada action, where a moved bead costs the forces of its whole slice (N² pair
# gradients).
# Beads, sweep: 1000 steps of four trapped bosons with the harmonic interaction as M grows.
# Every sample of a chain starts from a copy of the same thermalised configuration, so it runs
# the same trajectory.
function scaling_system(U, N, M; action = Primitive())
    s = System(HarmonicTrap(1.0), U; N, M, β = 2.0, L = 32.0, action, seed = 1234, initial_extent = 4.0)
    moves = (Displace(1.0), Reshape(5), Permute(5))
    thermalise!(s, moves; steps = 2_000)
    return s, moves
end

fixed_density_box(N) = System(NoPotential(), ContactInteraction(1.0; rmax = 1.5, ngrid = 32); N, M = 20, β = 2.0, L = 2.0 * sqrt(N), seed = 1234)
sweep_steps(s) = round(Int, nparticles(s) * (1 + 2 * max(1.0, nslices(s) / 2)))

function benchmark_scaling!(SUITE::BenchmarkGroup)
    for N in (16, 64, 256)
        s = fixed_density_box(N)
        moves = canonical_moves(s)
        k = sweep_steps(s)
        thermalise!(s, moves; steps = 20k)
        start = (s, moves)
        SUITE["Scaling"]["Particles at fixed density, contact box"]["N=$N"] =
            @benchmarkable measure!(x[1], x[2], (); steps = $k) setup = (x = deepcopy($start)) evals = 1 seconds = 1
    end
    for N in (8, 32)
        start = scaling_system(HarmonicInteraction(1.0), N, 20)
        SUITE["Scaling"]["Particles, HarmonicInteraction"]["N=$N"] =
            @benchmarkable measure!(x[1], x[2], (); steps = 1_000) setup = (x = deepcopy($start)) evals = 1 seconds = 1
    end
    for N in (8, 32)
        start = scaling_system(HarmonicInteraction(1.0), N, 20; action = TakahashiImada())
        SUITE["Scaling"]["Particles, HarmonicInteraction, TakahashiImada"]["N=$N"] =
            @benchmarkable measure!(x[1], x[2], (); steps = 1_000) setup = (x = deepcopy($start)) evals = 1 seconds = 1
    end
    for M in (16, 256)
        start = scaling_system(HarmonicInteraction(1.0), 4, M)
        SUITE["Scaling"]["Beads, sweep"]["M=$M"] =
            @benchmarkable measure!(x[1], x[2], (); steps = 1_000) setup = (x = deepcopy($start)) evals = 1 seconds = 1
    end
    return SUITE
end
