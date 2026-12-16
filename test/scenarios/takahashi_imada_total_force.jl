# The Takahashi-Imada action with a pair potential, where the correction is the squared
# total force on every particle (docs/derivations.md §17), against exact results at a fixed
# number of beads. With the harmonic pair potential every factor stays Gaussian. Three
# particles are the smallest system in which the force on one particle has two pair terms,
# so that their product enters the weight. The time step is as large as the period of the
# stiffest mode, far beyond where the action is accurate: the references are exact at any
# time step, and the force term is then of the order of the potential term, so a move that
# left it out would show.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))

const β, M, κ = 4.0, 4, 2.0

build(N, seed) = System(HarmonicTrap(1.0), HarmonicInteraction(κ); N, M, β, L = 200.0, action = TakahashiImada(), seed, initial_extent = 2.0)

@testset "The exact references are fourth order and consistent" begin
    continuum = first(ti_pair_bosons(β, 4096, 2, 3; κ))
    fourth(M) = abs(first(ti_pair_bosons(β, M, 2, 3; κ)) - continuum)
    @test log2(fourth(64) / fourth(128)) ≈ 4 atol = 0.02
    # the limit is that of the primitive action, which is still 10⁻⁴ away at 256 beads
    limit = exact_energy_2(β, 16384, 2; κ, bosons = true)
    @test first(ti_pair_bosons(β, 64, 2, 2; κ)) ≈ limit atol = 1.0e-5
    @test abs(exact_energy_2(β, 256, 2; κ, bosons = true) - limit) > 1.0e-4
    # two particles: the general reference is the one written in the relative coordinate
    @test first(ti_pair_bosons(β, M, 2, 2; κ)) ≈ ti_energy_2(β, M, 2; κ, bosons = true)
    @test ti_pair_bosons(β, M, 2, 2; κ)[2][2] ≈ ti_exchange_probability(β, M, 2, κ)
    @test ti_pair_energy(β, M, 2, 2; κ) ≈ ti_energy_2(β, M, 2; κ, bosons = false)
end

@testset "Three distinguishable particles" begin
    s = build(3, 61)
    (E,) = sample!(s, (Displace(1.0), Reshape(3)), (ThermodynamicEnergy(s),); steps = 1_500_000)
    exact = ti_pair_energy(β, M, 2, 3; κ)
    @info "total force, three distinguishable particles" exact energy = estimate(E)
    @test agrees(estimate(E), exact)
end

@testset "Two particles, pair distance at the shifted beads, bosons = $bosons" for (bosons, seed) in ((false, 62), (true, 63))
    s = build(2, seed)
    moves = bosons ? (Displace(1.0), Reshape(3), Permute(3)) : (Displace(1.0), Reshape(3))
    E, G = sample!(s, moves, (ThermodynamicEnergy(s), PairDistance(s; rmax = 6.0)); steps = 1_500_000)
    @info "total force, two particles" bosons energy = estimate(E) exact = ti_energy_2(β, M, 2; κ, bosons) r2 = estimate(G) exact_r2 = ti_pair_r2(β, M, 2; κ, bosons)
    @test agrees(estimate(E), ti_energy_2(β, M, 2; κ, bosons))
    @test !agrees(estimate(E), exact_energy_2(β, M, 2; κ, bosons))
    @test agrees(estimate(G), ti_pair_r2(β, M, 2; κ, bosons))
    # the beads themselves, and the beads shifted by the force of the trap alone, lie far off
    scale = ti_scale(β / M, relative_ω(κ))
    @test !agrees(estimate(G), ti_pair_r2(β, M, 2; κ, bosons) / scale^2)
    @test !agrees(estimate(G), ti_pair_r2(β, M, 2; κ, bosons) * (ti_scale(β / M) / scale)^2)
end

# Every move in turn carries most of the selection weight. The energy and the cycle
# fractions of three bosons test its acceptance with the force term of three particles.
const SETS = (
    "Displace" => () -> (Displace(1.0; weight = 8), Reshape(3), Permute(3)),
    "Reshape" => () -> (Displace(1.0), Reshape(3; weight = 8), Permute(3)),
    "Permute" => () -> (Displace(1.0), Reshape(3), Permute(3; weight = 8)),
    "OpenClose" => () -> (Displace(1.0), Reshape(3), OpenClose(3; sector_weight = 0.3, weight = 8), AdvanceRecede(2), Swap(2)),
    "AdvanceRecede" => () -> (Displace(1.0), Reshape(3), OpenClose(3; sector_weight = 0.3), AdvanceRecede(2; weight = 8), Swap(2)),
    "Swap" => () -> (Displace(1.0), Reshape(3), OpenClose(3; sector_weight = 0.3), AdvanceRecede(2), Swap(2; weight = 8)),
)

@testset "Three bosons, $name carries the weight" for (i, (name, moves)) in enumerate(SETS)
    s = build(3, 70 + i)
    E, C = sample!(s, moves(), (ThermodynamicEnergy(s), PermutationCycles(s)); thermalisation = 50_000, steps = 3_000_000)
    exact, fractions = ti_pair_bosons(β, M, 2, 3; κ)
    _, sampled = distribution(C)
    @info "total force, three bosons, $name" exact energy = estimate(E) exchange = estimate(C) exact_exchange = 1 - fractions[1] sampled fractions
    @test agrees(estimate(E), exact)
    @test agrees(estimate(C), 1 - fractions[1])
    @test sampled ≈ fractions atol = 0.02
    @test PathIntegralMonteCarlo.check_invariants(s)
end

# Swap rewrites one window per attempt, so its force term moves the energy least. With three
# beads per worldline at τ = 2 and the window of M - 1 links it carries the weight with a
# margin: without the force term of Swap the energy is 15 standard errors off.
@testset "Three bosons, Swap carries the weight at τ = 2" begin
    β, M = 6.0, 3
    s = System(HarmonicTrap(1.0), HarmonicInteraction(κ); N = 3, M, β, L = 200.0, action = TakahashiImada(), seed = 77, initial_extent = 2.0)
    moves = (Displace(1.0), Reshape(3), OpenClose(3; sector_weight = 0.3), AdvanceRecede(2), Swap(2; weight = 20))
    (E,) = sample!(s, moves, (ThermodynamicEnergy(s),); thermalisation = 50_000, steps = 3_000_000)
    exact, _ = ti_pair_bosons(β, M, 2, 3; κ)
    @info "total force, three bosons, Swap at τ = 2" exact energy = estimate(E)
    @test agrees(estimate(E), exact)
    @test PathIntegralMonteCarlo.check_invariants(s)
end

# With a repulsive pair potential and a trap every recede step of AdvanceRecede is accepted in
# the sampled states, whatever its force term is, so a test there cannot see the term. An
# attractive pair potential makes the weight of a removal fall below one for some beads, and the
# force term then decides: at τ = 8 without the force term of the head step or of the tail step
# the energy is 9.6 and 10.3 standard errors off.
@testset "Three bosons, the recede steps carry the weight with an attractive pair potential" begin
    β, M, κ = 24.0, 3, -0.3
    s = System(HarmonicTrap(1.0), HarmonicInteraction(κ); N = 3, M, β, L = 200.0, action = TakahashiImada(), seed = 5, initial_extent = 2.0)
    moves = (Displace(1.0), Reshape(3), OpenClose(3; sector_weight = 0.3), AdvanceRecede(2; weight = 8), Swap(2))
    (E,) = sample!(s, moves, (ThermodynamicEnergy(s),); thermalisation = 50_000, steps = 2_000_000)
    exact, _ = ti_pair_bosons(β, M, 2, 3; κ)
    @info "total force, three bosons, recede steps, attractive pair" exact energy = estimate(E)
    @test agrees(estimate(E), exact)
    @test PathIntegralMonteCarlo.check_invariants(s)
end
