# The worm moves and the canonical moves sample the same distribution: three bosons in the
# trap with a harmonic pair interaction against the exact finite-M energy, pair distance and
# cycle-length fractions (`exact_3bosons`, test/helpers/references.jl). The stiff pair puts
# about a third of the particles in each cycle length, so every exchange enters. The worm set
# reaches every observable only through open links next to other particles: a pair action
# read for a link that is absent would show here.
using PIMC, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))

@testset "Three interacting bosons, $name moves" for (name, moves, seed) in (
        ("canonical", (Displace(1.0), Reshape(4), Permute(4)), 51),
        ("worm", (Displace(1.0), Reshape(4), OpenClose(7; sector_weight = 0.2), AdvanceRecede(3), Swap(4; weight = 4)), 52),
    )
    β, M, κ = 1.5, 8, 2.0
    s = System(HarmonicTrap(1.0), HarmonicInteraction(κ); N = 3, M, β, L = 40.0, seed)
    E, G, C = sample!(
        s, moves, (ThermodynamicEnergy(s), PairDistance(s), PermutationCycles(s));
        thermalisation = 50_000, steps = 1_500_000,
    )
    exact, r2, exchanged, fractions = exact_3bosons(β, M, 2; κ)
    lengths, sampled = distribution(C)
    @info "three interacting bosons, $name moves" exact energy = estimate(E) r2 pair = estimate(G) exchanged exchange = estimate(C) fractions sampled
    @test agrees(estimate(E), exact)
    @test agrees(estimate(G), r2)
    @test agrees(estimate(C), exchanged)
    @test lengths == 1:3
    @test sampled ≈ fractions atol = 0.02
end
