# The stationary distribution does not remember where the chain started: the spread of the
# initial paths and the sector in which the measured run begins must not show in the results.
# Two bosons in the trap with a harmonic pair interaction have exact finite-M values to hold
# every start against.
using PIMC, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))

const β, M, κ = 1.0, 12, 0.5
bosons(; seed, initial_extent, N = 2) =
    System(HarmonicTrap(1.0), HarmonicInteraction(κ); N, M, β, L = 200.0, seed, initial_extent)

function check(s, moves; steps = 2_000_000)
    E, G, C = ThermodynamicEnergy(s), PairDistance(s), PermutationCycles(s)
    measure!(s, moves, (E, G, C); steps, every = 10)
    @test agrees(estimate(E), exact_energy_2(β, M, 2; κ, bosons = true))
    @test agrees(estimate(G), exact_pair_r2(β, M, 2; κ, bosons = true))
    @test agrees(estimate(C), exchange_probability(β, M, 2, κ))
    return estimate(E)
end

# From paths on top of each other to paths spread over forty cloud sizes, where the first
# moves of the chain are a descent into the trap.
@testset "Results do not depend on the spread of the initial paths, $name moves, extent $initial_extent" for
    (name, moves) in (("canonical", canonical_moves), ("worm", worm_moves)), (initial_extent, seed) in ((0.01, 1), (1.0, 2), (30.0, 3))

    s = bosons(; seed, initial_extent)
    set = moves(s)
    thermalise!(s, set; steps = 50_000)
    E = check(s, set)
    @info "start independence, $name moves, initial extent $initial_extent" E exact = exact_energy_2(β, M, 2; κ, bosons = true)
end

# The worm moves from the default start: the same, whether the measured run begins with
# every worldline closed or with a worm open.
@testset "Results do not depend on the sector in which the run starts ($start)" for
    (start, seed) in ((Sector.Z, 4), (Sector.G, 5))

    s = System(HarmonicTrap(1.0), HarmonicInteraction(κ); N = 2, M, β, L = 200.0, seed)
    moves = worm_moves(s)
    thermalise!(s, moves; steps = 50_000)
    for _ in 1:100_000
        sector(s) == start && break
        measure!(s, moves, (); steps = 1)
    end
    @test sector(s) == start
    E = check(s, moves)
    @info "start independence, worm moves, run started in $start" E exact = exact_energy_2(β, M, 2; κ, bosons = true)
end

# Three bosons from the default start of three cloud sizes, in a box a few cloud sizes wide.
# The worm opens before the paths have relaxed; the chain must still return to the Z sector
# and give the energy of a canonical chain started inside the cloud. With this seed the worm
# once stayed open for the whole run (#16).
@testset "A worm chain from the default start agrees with a canonical chain" begin
    trapped(; seed, start...) = System(HarmonicTrap(1.0), HarmonicInteraction(κ); N = 3, M, β, L = 16.0, seed, start...)
    s, c = trapped(; seed = 5), trapped(; seed = 6, initial_extent = 0.5)
    energies = map(((s, worm_moves(s)), (c, canonical_moves(c)))) do (system, moves)
        thermalise!(system, moves; steps = 20_000)
        E = ThermodynamicEnergy(system)
        measure!(system, moves, (E,); steps = 2_000_000, every = 10)
        estimate(E)
    end
    (Ew, δw), (Ec, δc) = energies
    @info "start independence, worm chain from the default start" worm = energies[1] canonical = energies[2] deviation = (Ew - Ec) / hypot(δw, δc)
    @test abs(Ew - Ec) < 4 * hypot(δw, δc)
end
