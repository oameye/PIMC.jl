# Stationarity cases for docs/derivations.md §4 to §6 and §12: each runs one move with most of the
# selection weight on a system with exact finite-M results. Every exported move needs a case;
# test/moves/detailed_balance.jl checks that.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "references.jl"))
include(joinpath(@__DIR__, "worm_references.jl"))

# One case per move: the move under test carries most of the weight, and the exact
# finite-M observables it influences are compared within four standard errors.
function dominated_run(s, moves, observables; steps = 400_000)
    thermalise!(s, moves; steps = 20_000)
    measure!(s, moves, observables; steps, every = 10)
    return observables
end

const β, M = 1.0, 10

trap(N; interaction = NoInteraction(), seed) =
    System(HarmonicTrap(1.0), interaction; N, M, β, L = 200.0, dim = 2, λ = 0.5, seed, initial_extent = 2.0)

# The G-sector fraction needs a system on which Close is bounded (docs/derivations.md §12.5):
# the unit trap on a torus of side 3 at β = 3, M = 6, not the unbounded trap of the energies.
ring_trap(seed) = System(HarmonicTrap(1.0); N = 1, M = 6, β = 3.0, L = 3.0, dim = 2, λ = 0.5, seed)

# One particle with worm moves built by `moves(mbar)` with the sector weight 0.3: the exact
# Z-sector energy in the unbounded trap with the largest gap `mbar`, and the exact probability
# of the G sector in the trap on a torus with the largest gap `ring_mbar`, which ends the
# sector there.
function worm_case(moves, seed; mbar, ring_mbar)
    s = trap(1; seed)
    (E,) = dominated_run(s, moves(mbar), (ThermodynamicEnergy(s),))
    @test agrees(estimate(E), exact_energy_1(β, M, 2))
    g = g_fraction(r -> ring_trap(100 * seed + r), () -> moves(ring_mbar))
    return @test agrees(g, ring_trap_sector_probability(3.0, 6, 3.0, 2, 1; sector_weight = 0.3, mbar = ring_mbar))
end

# A trap shifted by a constant, a user potential through the public interface. With a shift
# the potential takes both signs, so the acceptances of AdvanceRecede at either end fall below
# one in both directions, which the unshifted trap never gives a recede; and a stiff trap
# varies along the few beads that a step adds or removes. P(G) then depends on the bead range
# that each end charges (docs/derivations.md §12).
struct ShiftedTrap <: PathIntegralMonteCarlo.AbstractPotential
    k::Float64
    shift::Float64
end
PathIntegralMonteCarlo.potential(V::ShiftedTrap, x::AbstractVector{Float64}) = 0.5 * V.k * sum(abs2, x) - V.shift
PathIntegralMonteCarlo.virial(V::ShiftedTrap, x::AbstractVector{Float64}) = V.k * sum(abs2, x)

# One particle in one dimension on a ring of side `L`, where Close is bounded
# (docs/derivations.md §12.5), M = 4, gaps up to 3, sector weight 1; P(G) to about 0.1 %.
function shifted_case(k, shift, seed; L)
    β, M = 2.0, 4
    τ = β / M
    closed, open, _ = coordinate_chains(x -> 0.5 * k * x^2 - shift, τ, L, 0.5, M)
    exact = sector_probability(c -> closed[c * M], ℓ -> open[ℓ], 1; sector_weight = 1.0, mbar = M - 1, λ = 0.5, τ, d = 1, M)
    moves() = (OpenClose(M - 1), AdvanceRecede(M; weight = 4), Reshape(2))
    build(r) = System(ShiftedTrap(k, shift); N = 1, M, β, L, dim = 1, λ = 0.5, seed = 100 * seed + r, initial_extent = 0.5)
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
        s = trap(2; interaction = HarmonicInteraction(κ), seed = 22)
        E, Ev, G = dominated_run(s, (Displace(1.0; weight = 9), Reshape(5)), (ThermodynamicEnergy(s), VirialEnergy(s), PairDistance(s)))
        @test agrees(estimate(E), exact_energy_2(β, M, 2; κ, bosons = false))
        @test agrees(estimate(Ev), exact_energy_2(β, M, 2; κ, bosons = false))
        @test agrees(estimate(G), exact_pair_r2(β, M, 2; κ, bosons = false))
        # in both sectors beside the worm moves: the open worldline moves with its cycle, and
        # only its present beads (one particle, P(G)) and links (two particles without Swap,
        # so distinguishable, ⟨r₁₂²⟩) carry weight
        worm_case(mbar -> (OpenClose(mbar; sector_weight = 0.3), AdvanceRecede(3), Reshape(5), Displace(1.0; weight = 8)), 32; mbar = M - 1, ring_mbar = 5)
        s = trap(2; interaction = HarmonicInteraction(κ), seed = 35)
        moves = (OpenClose(M - 1; sector_weight = 3.0), AdvanceRecede(3), Reshape(5), Displace(1.0; weight = 8))
        E, G = dominated_run(s, moves, (ThermodynamicEnergy(s), PairDistance(s)))
        @test agrees(estimate(E), exact_energy_2(β, M, 2; κ, bosons = false))
        @test agrees(estimate(G), exact_pair_r2(β, M, 2; κ, bosons = false))
        # three bosons, half of the time in an exchange of two beside the third particle: the
        # displaced cycle is evaluated against a particle outside it, across the link from one
        # member to the next. Few beads make that link a third of the pair term: dropping it
        # for cycles of two shifts ⟨r²⟩ by about 8 standard errors
        κ3, β3, M3 = 1.0, 2.0, 3
        s = System(HarmonicTrap(1.0), HarmonicInteraction(κ3); N = 3, M = M3, β = β3, L = 200.0, dim = 2, λ = 0.5, seed = 37, initial_extent = 2.0)
        E, G, C = dominated_run(s, (Displace(1.0; weight = 9), Permute(2), Reshape(2)), (ThermodynamicEnergy(s), PairDistance(s), PermutationCycles(s)))
        E3, r2, exchanged = pair_bosons(β3, M3, 2, 3; κ = κ3)
        @test agrees(estimate(E), E3)
        @test agrees(estimate(G), r2)
        return @test agrees(estimate(C), exchanged)
    end,
    # the largest gap is the whole worldline but one link, and a third of it: the G sector ends
    # at that gap, so the exact probability of the sector tests the limit too
    OpenClose => function ()
        worm_case(mbar -> (OpenClose(mbar; sector_weight = 0.3, weight = 4), AdvanceRecede(3), Reshape(5)), 25; mbar = M - 1, ring_mbar = 5)
        worm_case(mbar -> (OpenClose(mbar; sector_weight = 0.3, weight = 4), AdvanceRecede(3), Reshape(5)), 35; mbar = 3, ring_mbar = 2)
        return
    end,
    # grows and shrinks the worm at the head and at the tail; in the last case Reshape, which
    # acts on the present windows of the open worldline, carries the weight
    AdvanceRecede => function ()
        worm_case(mbar -> (OpenClose(mbar; sector_weight = 0.3), AdvanceRecede(3; weight = 4), Reshape(5)), 26; mbar = M - 1, ring_mbar = 5)
        worm_case(mbar -> (OpenClose(mbar; sector_weight = 0.3), AdvanceRecede(3; weight = 4), Reshape(5)), 36; mbar = 4, ring_mbar = 3)
        worm_case(mbar -> (OpenClose(mbar; sector_weight = 0.3), AdvanceRecede(3), Reshape(5; weight = 4)), 46; mbar = 4, ring_mbar = 3)
        # the potential at the old tail must not enter an advance, nor the bead after the
        # removed ones a recede: a shift upwards and a stiff trap of both signs
        shifted_case(1.0, -3.0, 47; L = 3.0)
        shifted_case(9.0, 1.5, 48; L = 2.5)
        return
    end,
    Swap => function ()
        # no Permute: permutations change only through the worm
        for (κ, seed) in ((0.0, 27), (2.0, 28))
            s = trap(2; interaction = HarmonicInteraction(κ), seed)
            moves = (OpenClose(M - 1; sector_weight = 0.3), AdvanceRecede(3), Swap(4; weight = 4), Reshape(5), Displace(1.0))
            E, C = dominated_run(s, moves, (ThermodynamicEnergy(s), PermutationCycles(s)))
            @test agrees(estimate(C), exchange_probability(β, M, 2, κ))
            @test agrees(estimate(E), exact_energy_2(β, M, 2; κ, bosons = true))
        end
        return
    end,
    Permute => function ()
        for (κ, seed) in ((0.0, 23), (2.0, 24))
            s = trap(2; interaction = HarmonicInteraction(κ), seed)
            E, Ev, C = dominated_run(s, (Permute(5; weight = 4), Reshape(5)), (ThermodynamicEnergy(s), VirialEnergy(s), PermutationCycles(s)))
            @test agrees(estimate(C), exchange_probability(β, M, 2, κ))
            @test agrees(estimate(E), exact_energy_2(β, M, 2; κ, bosons = true))
            @test agrees(estimate(Ev), exact_energy_2(β, M, 2; κ, bosons = true))
        end
        return
    end,
    MultiTryDisplace => function ()
        κ = 2.0
        s = trap(2; interaction = HarmonicInteraction(κ), seed = 51)
        E, Ev, G = dominated_run(s, (MultiTryDisplace(1.0; trials = 4, weight = 9), Reshape(5)), (ThermodynamicEnergy(s), VirialEnergy(s), PairDistance(s)))
        @test agrees(estimate(E), exact_energy_2(β, M, 2; κ, bosons = false))
        @test agrees(estimate(Ev), exact_energy_2(β, M, 2; κ, bosons = false))
        @test agrees(estimate(G), exact_pair_r2(β, M, 2; κ, bosons = false))
        κ3, β3, M3 = 1.0, 2.0, 3
        s3 = System(HarmonicTrap(1.0), HarmonicInteraction(κ3); N = 3, M = M3, β = β3, L = 200.0, dim = 2, λ = 0.5, seed = 52, initial_extent = 2.0)
        E3o, G3o, C3o = dominated_run(s3, (MultiTryDisplace(1.0; trials = 4, weight = 9), Permute(2), Reshape(2)), (ThermodynamicEnergy(s3), PairDistance(s3), PermutationCycles(s3)))
        E3, r2, exchanged = pair_bosons(β3, M3, 2, 3; κ = κ3)
        @test agrees(estimate(E3o), E3)
        @test agrees(estimate(G3o), r2)
        return @test agrees(estimate(C3o), exchanged)
    end,
    EventChainDisplace => function ()
        # Two bosons with NoPotential and HarmonicInteraction(κ) in a large box separate into a
        # free centre of mass (exact energy d / (2β)) and a relative harmonic mode of mass 1/2
        # and frequency ω = √(2κ).
        κ = 2.0
        τ, ω, d = β / M, sqrt(2κ), 2
        a = d * mode_lnz(periodic(M), τ, ω)
        b = d * mode_lnz(antiperiodic(M), τ, ω)
        p_ex = 1 / (1 + exp(a - b))
        E_exact = d / (2β) + (1 - p_ex) * d * mode_energy(periodic(M), τ, ω, M) + p_ex * d * mode_energy(antiperiodic(M), τ, ω, M)
        r2_exact = (1 - p_ex) * d * mode_x2(periodic(M), τ, ω, M, 0.5) + p_ex * d * mode_x2(antiperiodic(M), τ, ω, M, 0.5)
        s = System(NoPotential(), HarmonicInteraction(κ); N = 2, M, β, L = 200.0, dim = d, λ = 0.5, seed = 53, initial_extent = 2.0)
        E, G, C = dominated_run(s, (EventChainDisplace(2.0; weight = 9), Permute(5), Reshape(5)), (ThermodynamicEnergy(s), PairDistance(s), PermutationCycles(s)))
        @test agrees(estimate(E), E_exact)
        @test agrees(estimate(G), r2_exact)
        return @test agrees(estimate(C), p_ex)
    end,
)
