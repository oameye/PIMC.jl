# The worm moves and the canonical moves sample the same distribution. For three bosons with
# a pair interaction there is no closed form, but the two move sets must agree, and the worm
# set reaches every observable only through open links next to other particles: a pair action
# read for a link that is absent would show here.
using PIMC, Test
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))

@testset "Worm and canonical moves agree for three interacting bosons" begin
    build(seed) = System(HarmonicTrap(1.0), HarmonicInteraction(2.0); N = 3, M = 8, β = 1.5, L = 40.0, seed)
    function run(moves, seed)
        s = build(seed)
        E, G, C = sample!(
            s, moves, (ThermodynamicEnergy(s), PairDistance(s), PermutationCycles(s));
            thermalisation = 50_000, steps = 1_500_000,
        )
        return estimate(E), estimate(G), estimate(C)
    end
    canonical = run((Displace(1.0), Reshape(4), Permute(4)), 51)
    worm = run((Displace(1.0), Reshape(4), OpenClose(7; sector_weight = 0.2), AdvanceRecede(3), Swap(4; weight = 4)), 52)
    @info "three interacting bosons" canonical worm
    for (a, b) in zip(canonical, worm)
        @test abs(a.mean - b.mean) < 4 * hypot(a.error, b.error)
    end
end
