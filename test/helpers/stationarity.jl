# Stationarity cases for docs/derivations.md §4 to §6 and §12: each runs one move with most of the
# selection weight on a system with exact finite-M results. Every exported move needs a case;
# test/moves/detailed_balance.jl checks that.
using PIMC, Test
include(joinpath(@__DIR__, "references.jl"))

# One case per move: the move under test carries most of the weight, and the exact
# finite-M observables it influences are compared within four standard errors.
function dominated_run(s, moves, observables; steps = 400_000)
    thermalise!(s, moves; steps = 20_000)
    measure!(s, moves, observables; steps, every = 10)
    return observables
end

const β, M = 1.0, 10

# Fraction of samples in the G sector, with the error from the spread over independent
# replicas: the open ratio of a stretched link is heavy-tailed, so G sojourns are too, and a
# single chain's binning error is not reliable for this observable (docs/derivations.md §12).
function g_fraction(build, moves; replicas = 8, samples = 50_000)
    means = map(1:replicas) do r
        s = build(r)
        measure!(s, moves, (); steps = 20_000)   # warm up without tuning: the weight stays fixed
        count = 0
        for _ in 1:samples
            measure!(s, moves, (); steps = 5)
            count += sector(s) == Sector.G
        end
        count / samples
    end
    m = sum(means) / replicas
    return m, sqrt(sum(abs2, means .- m) / (replicas - 1) / replicas)
end
trap(N; interaction = NoInteraction(), seed) =
    System(HarmonicTrap(1.0), interaction; N, M, β, L = 200.0, dim = 2, λ = 0.5, seed, initial_extent = 2.0)

cases = Dict{Type, Function}(
    Reshape => function ()
        s = trap(1; seed = 21)
        (E,) = dominated_run(s, (Reshape(5),), (ThermodynamicEnergy(s),))
        return @test agrees(estimate(E), exact_energy_1(β, M, 2))
    end,
    Displace => function ()
        κ = 2.0
        s = trap(2; interaction = HarmonicPair(κ), seed = 22)
        E, G = dominated_run(s, (Displace(1.0; weight = 9), Reshape(5)), (ThermodynamicEnergy(s), PairDistance(s)))
        @test agrees(estimate(E), exact_energy_2(β, M, 2; κ, bosons = false))
        return @test agrees(estimate(G), exact_pair_r2(β, M, 2; κ, bosons = false))
    end,
    OpenClose => function ()
        moves = (OpenClose(M - 1; sector_weight = 0.3, weight = 4), AdvanceRecede(3), Reshape(5))
        s = trap(1; seed = 25)
        (E,) = dominated_run(s, moves, (ThermodynamicEnergy(s),))
        @test agrees(estimate(E), exact_energy_1(β, M, 2))
        moves = (OpenClose(M - 1; sector_weight = 0.3, weight = 4), AdvanceRecede(3), Reshape(5))
        g = g_fraction(r -> trap(1; seed = 100 + r), moves)
        return @test agrees(g, worm_sector_probability(β, M, 2; weight = 0.3, mbar = M - 1, gmax = M - 1))
    end,
    AdvanceRecede => function ()
        moves = (OpenClose(M - 1; sector_weight = 0.3), AdvanceRecede(3; weight = 4), Reshape(5))
        s = trap(1; seed = 26)
        (E,) = dominated_run(s, moves, (ThermodynamicEnergy(s),))
        @test agrees(estimate(E), exact_energy_1(β, M, 2))
        moves = (OpenClose(M - 1; sector_weight = 0.3), AdvanceRecede(3; weight = 4), Reshape(5))
        g = g_fraction(r -> trap(1; seed = 200 + r), moves)
        return @test agrees(g, worm_sector_probability(β, M, 2; weight = 0.3, mbar = M - 1, gmax = M - 1))
    end,
    Swap => function ()
        # no Permute: permutations change only through the worm
        for (κ, seed) in ((0.0, 27), (2.0, 28))
            s = trap(2; interaction = HarmonicPair(κ), seed)
            moves = (OpenClose(M - 1; sector_weight = 0.3), AdvanceRecede(3), Swap(4; weight = 4), Reshape(5), Displace(1.0))
            E, C = dominated_run(s, moves, (ThermodynamicEnergy(s), PermutationCycles(s)))
            @test agrees(estimate(C), exchange_probability(β, M, 2, κ))
            @test agrees(estimate(E), exact_energy_2(β, M, 2; κ, bosons = true))
        end
        return
    end,
    Permute => function ()
        for (κ, seed) in ((0.0, 23), (2.0, 24))
            s = trap(2; interaction = HarmonicPair(κ), seed)
            E, C = dominated_run(s, (Permute(5; weight = 4), Reshape(5)), (ThermodynamicEnergy(s), PermutationCycles(s)))
            @test agrees(estimate(C), exchange_probability(β, M, 2, κ))
            @test agrees(estimate(E), exact_energy_2(β, M, 2; κ, bosons = true))
        end
        return
    end,
)
