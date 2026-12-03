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

# One trapped particle with worm moves: the Z-sector energy and the probability of the G
# sector, both exact at finite M.
function worm_case(moves, mbar, seed)
    s = trap(1; seed)
    (E,) = dominated_run(s, moves(mbar), (ThermodynamicEnergy(s),))
    @test agrees(estimate(E), exact_energy_1(β, M, 2))
    g = g_fraction(r -> trap(1; seed = 100 * seed + r), moves(mbar))
    return @test agrees(g, worm_sector_probability(β, M, 2; weight = 0.3, mbar))
end

# A trap shifted by a constant, a user potential through the public interface. With a shift
# the potential takes both signs, so the acceptances of AdvanceRecede at either end fall below
# one in both directions, which the unshifted trap never gives a recede; and a stiff trap
# varies along the few beads that a step adds or removes. P(G) then depends on the bead range
# that each end charges (docs/derivations.md §12).
struct ShiftedTrap <: PIMC.AbstractPotential
    k::Float64
    shift::Float64
end
PIMC.potential(V::ShiftedTrap, x::AbstractVector{Float64}) = 0.5 * V.k * sum(abs2, x) - V.shift
PIMC.virial(V::ShiftedTrap, x::AbstractVector{Float64}) = V.k * sum(abs2, x)

# One particle in one dimension, M = 4, gaps up to 3, sector weight 1; P(G) to about 0.1 %.
function shifted_case(k, shift, seed)
    β, M = 2.0, 4
    moves = (OpenClose(M - 1), AdvanceRecede(M; weight = 4), Reshape(2))
    build(r) = System(ShiftedTrap(k, shift); N = 1, M, β, L = 200.0, dim = 1, λ = 0.5, seed = 100 * seed + r, initial_extent = 0.5)
    exact = worm_sector_probability(β, M, 1; weight = 1.0, mbar = M - 1, ω = sqrt(k), shift)
    return @test agrees(g_fraction(build, moves; replicas = 16, samples = 200_000), exact)
end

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
        @test agrees(estimate(G), exact_pair_r2(β, M, 2; κ, bosons = false))
        # in both sectors beside the worm moves: the open worldline moves with its cycle, and
        # only its present beads (one particle, P(G)) and links (two particles without Swap,
        # so distinguishable, ⟨r₁₂²⟩) carry weight
        worm_case(mbar -> (OpenClose(mbar; sector_weight = 0.3), AdvanceRecede(3), Reshape(5), Displace(1.0; weight = 8)), M - 1, 32)
        s = trap(2; interaction = HarmonicPair(κ), seed = 35)
        moves = (OpenClose(M - 1; sector_weight = 3.0), AdvanceRecede(3), Reshape(5), Displace(1.0; weight = 8))
        E, G = dominated_run(s, moves, (ThermodynamicEnergy(s), PairDistance(s)))
        @test agrees(estimate(E), exact_energy_2(β, M, 2; κ, bosons = false))
        return @test agrees(estimate(G), exact_pair_r2(β, M, 2; κ, bosons = false))
    end,
    # the largest gap is the whole worldline but one link, and a third of it: the G sector ends
    # at that gap, so the exact probability of the sector tests the limit too
    OpenClose => function ()
        worm_case(mbar -> (OpenClose(mbar; sector_weight = 0.3, weight = 4), AdvanceRecede(3), Reshape(5)), M - 1, 25)
        worm_case(mbar -> (OpenClose(mbar; sector_weight = 0.3, weight = 4), AdvanceRecede(3), Reshape(5)), 3, 35)
        return
    end,
    # grows and shrinks the worm at the head and at the tail; in the last case Reshape, which
    # acts on the present windows of the open worldline, carries the weight
    AdvanceRecede => function ()
        worm_case(mbar -> (OpenClose(mbar; sector_weight = 0.3), AdvanceRecede(3; weight = 4), Reshape(5)), M - 1, 26)
        worm_case(mbar -> (OpenClose(mbar; sector_weight = 0.3), AdvanceRecede(3; weight = 4), Reshape(5)), 4, 36)
        worm_case(mbar -> (OpenClose(mbar; sector_weight = 0.3), AdvanceRecede(3), Reshape(5; weight = 4)), 4, 46)
        # the potential at the old tail must not enter an advance, nor the bead after the
        # removed ones a recede: a shift upwards and a stiff trap of both signs
        shifted_case(1.0, -3.0, 47)
        shifted_case(9.0, 1.5, 48)
        return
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
