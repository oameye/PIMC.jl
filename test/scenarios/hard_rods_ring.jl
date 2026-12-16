# Hard rods of length a on a ring against the Tonks mapping onto hard points in the reduced
# length L - N a, with the twist of the momenta by the total momentum that the ring imposes
# (`hard_rod_ring_energy` in test/helpers/hard_rods.jl; docs/derivations.md §18).
#
# Without an external potential the pair-product weight of two rods is their exact
# propagator over each time step, so for N = 2 the sampled distribution is the exact one at
# any M, except for the images the reading of a pair link leaves out (docs/derivations.md §1,
# §18). For N > 2 the pair product is not exact at finite τ, and the four-rod comparison is
# with the continuum, at a time step whose error was measured.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))
include(joinpath(@__DIR__, "..", "helpers", "hard_rods.jl"))

const β, λ = 1.0, 0.5

@testset "The references agree: Bethe ansatz, centre of mass and relative coordinate, hard points" begin
    for (a, L) in ((0.0, 4.0), (0.5, 4.0), (1.0, 5.0))
        @test hard_rod_ring_energy(2, a, β, L; window = 30) ≈ hard_rod_pair(a, β, L).energy rtol = 1.0e-12
    end
    # hard points (a = 0) are free fermions, with periodic momenta for odd N and antiperiodic
    # for even N, through the cycle recursion with the sign (-1)^(k+1) of a fermion cycle of k
    function fermions(N, L)
        cycle(k) = free_cycle(k, β, L, λ; twist = iseven(N) ? π : 0.0)
        return first(ideal_bosons(k -> (-1)^(k + 1) * cycle(k).z, k -> cycle(k).energy, N))
    end
    @test hard_rod_ring_energy(2, 0.0, β, 4.0; window = 30) ≈ fermions(2, 4.0) rtol = 1.0e-12
    @test hard_rod_ring_energy(4, 0.0, β, 10.0; window = 30) ≈ fermions(4, 10.0) rtol = 1.0e-12
    @test hard_rod_ring_energy(4, 1.0, β, 10.0; window = 25) ≈ hard_rod_ring_energy(4, 1.0, β, 10.0; window = 35) rtol = 1.0e-12
end

# Two rods of length 0.5 on a ring of L = 4 at σ = 2λτ = 0.05: the left-out images weigh below
# exp(-L²/(8σ)) = e⁻⁴⁰ per link, and the image of the far face of the core
# exp(-(L - 2a)²/(4σ)) = e⁻⁴⁵, so the comparison is exact to far below the statistical error.
# The steps keep the energy of rods of half the length, the radius for the length, at 6 errors
# or more.
@testset "Two hard rods on a ring, $name moves" for (name, build, seed, steps) in
    (("canonical", canonical_moves, 81, 1_000_000), ("worm", worm_moves, 82, 2_000_000))
    a, L, M = 0.5, 4.0, 20
    exact = hard_rod_pair(a, β, L).energy
    s = System(NoPotential(), HardRodInteraction(a); N = 2, M, β, L, λ, dim = 1, seed)
    E, = sample!(s, build(s), (ThermodynamicEnergy(s),); steps)
    @info "two hard rods on a ring, $name moves" exact energy = estimate(E)
    @test agrees(estimate(E), exact)
end

# Two rods of length 0.5 on a ring of L = 5 at four beads, σ = 0.25: the free length beside the
# core is L - 2a = 8√σ, the smallest System accepts. The relative coordinate passes the antipode
# often, and the images left out weigh below e⁻⁸ per link; with 1.6·10⁷ steps the energy agreed
# with the exact one, 0.0028 ± 0.0023 and 0.0029 ± 0.0031 above it under the canonical and the
# worm moves. The steps keep the energy of rods of half the length at 6 errors or more.
@testset "Two hard rods on a small hot ring, $name moves" for (name, build, seed, steps) in
    (("canonical", canonical_moves, 83, 1_500_000), ("worm", worm_moves, 84, 2_000_000))
    a, L, M = 0.5, 5.0, 4
    exact = hard_rod_pair(a, β, L).energy
    s = System(NoPotential(), HardRodInteraction(a); N = 2, M, β, L, λ, dim = 1, seed)
    E, = sample!(s, build(s), (ThermodynamicEnergy(s),); steps)
    @info "two hard rods on a small hot ring, $name moves" exact energy = estimate(E)
    @test agrees(estimate(E), exact)
end

# Four rods of length 1 on a ring of L = 10 at τ = 0.1 against the Tonks mapping. The pair
# product is not exact for N > 2: measured offline against the continuum, with 3·10⁷ steps
# in three chains, the deviation is -0.022 ± 0.003 at τ = 0.25 and 0.003 ± 0.005 at τ = 0.1,
# the time step used here, and -0.007 ± 0.004 at τ = 0.05 with 1.1·10⁸ steps in seven. Hard points on L - N a = 6 without the twist of the momenta lie 0.081 lower, a
# difference this run resolves.
@testset "Four hard rods on a ring against the Tonks mapping (τ = 0.1, not exact)" begin
    N, a, L, M = 4, 1.0, 10.0, 10
    exact = hard_rod_ring_energy(N, a, β, L; window = 25)
    untwisted = hard_rod_ring_energy(N, 0.0, β, L - N * a; window = 25)
    s = System(NoPotential(), HardRodInteraction(a); N, M, β, L, λ, dim = 1, seed = 85)
    E, = sample!(s, canonical_moves(s), (ThermodynamicEnergy(s),); steps = 10_000_000)
    @info "four hard rods on a ring" exact untwisted energy = estimate(E)
    @test agrees(estimate(E), exact)
    @test abs(untwisted - exact) > 6 * estimate(E).error
end
