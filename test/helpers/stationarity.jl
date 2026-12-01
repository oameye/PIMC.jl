# Stationarity cases for docs/derivations.md §4 to §6: each runs one move with most of the
# weight on a system with exact finite-M results. Every exported move needs a case;
# test/moves/detailed_balance.jl checks that.
using PIMC, Test
include(joinpath(@__DIR__, "references.jl"))

# One case per move: the move under test carries most of the weight, and the exact
# finite-M observables it influences are compared within four standard errors.
function dominated_run(s, moves, weights, measurements; steps = 400_000)
    thermalise!(s, moves, 20_000; weights)
    run!(s, moves, steps, measurements; every = 10, weights)
    return measurements
end

const β, M = 1.0, 10
trap(N; interaction = NoInteraction(), seed) =
    System(HarmonicTrap(1.0), interaction; N, M, β, L = 100.0, dim = 2, λ = 0.5, seed, initial_extent = 2.0)

cases = Dict{Type, Function}(
    Reshape => function ()
        s = trap(1; seed = 21)
        (E,) = dominated_run(s, (Reshape(5),), (1.0,), (Energy(),))
        return @test agrees(estimate(E), exact_energy_1(β, M, 2))
    end,
    CenterOfMass => function ()
        κ = 2.0
        s = trap(2; interaction = HarmonicPair(κ), seed = 22)
        E, G = dominated_run(s, (CenterOfMass(1.0), Reshape(5)), (9.0, 1.0), (Energy(), PairCorrelation(s)))
        @test agrees(estimate(E), exact_energy_2(β, M, 2; κ, bosons = false))
        return @test agrees(estimate(G), exact_pair_r2(β, M, 2; κ, bosons = false))
    end,
    Swap => function ()
        for (κ, seed) in ((0.0, 23), (2.0, 24))
            s = trap(2; interaction = HarmonicPair(κ), seed)
            E, C = dominated_run(s, (Swap(5), Reshape(5)), (4.0, 1.0), (Energy(), PermutationCycles(s)))
            @test agrees(estimate(C), exchange_probability(β, M, 2, κ))
            @test agrees(estimate(E), exact_energy_2(β, M, 2; κ, bosons = true))
        end
        return
    end,
)
