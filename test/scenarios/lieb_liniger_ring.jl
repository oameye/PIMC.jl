# Two bosons on a ring with the contact interaction g δ(x₁ - x₂), against the Bethe ansatz,
# and at g = Inf, the hard core `HardRodInteraction(0)`, against two free fermions with antiperiodic momenta (Bose-Fermi mapping)
# (`ring_pair` in test/helpers/lieb_liniger.jl).
#
# Without an external potential the pair-product weight of two particles is their exact
# propagator over each time step, so the sampled distribution is the exact one at any M,
# except for what the pair action leaves out on the ring (docs/derivations.md §1, §18): the
# other images of the two particles' links and of contact, of weight below exp(-L²/(8σ)) =
# e⁻⁴⁰ per link here (σ = 2λτ = 0.05, L = 4), so the comparison is exact to far below the
# statistical error.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))
include(joinpath(@__DIR__, "..", "helpers", "lieb_liniger.jl"))
include(joinpath(@__DIR__, "..", "helpers", "hard_rods.jl"))

const β, M, L, λ = 1.0, 20, 4.0, 0.5

@testset "Bethe ansatz: the free and the hard-core limits" begin
    # g → 0: ideal bosons on the ring, from the cycle sums of references.jl
    @test ring_pair(1.0e-9, β, L).energy ≈ free_bosons(β, L, λ, 1, 2)[1] rtol = 1.0e-6
    # g = Inf: two fermions with antiperiodic momenta, rods of length 0 (test/helpers/hard_rods.jl)
    @test ring_pair(Inf, β, L).energy ≈ hard_rod_pair(0.0, β, L).energy rtol = 1.0e-10
end

# The energies at g = 2 and g = Inf differ by 0.197, 6.4 errors of the worm chain at 1.2·10⁶
# steps; free bosons lie 9 errors below g = 2.
@testset "Two bosons on a ring, g = $g, $name moves" for g in (2.0, Inf), (name, build, seed) in
        (("canonical", canonical_moves, 61), ("worm", worm_moves, 62))
    exact = ring_pair(g, β, L).energy
    U = isinf(g) ? HardRodInteraction(0) : LiebLinigerInteraction(g)
    s = System(NoPotential(), U; N = 2, M, β, L, λ, dim = 1, seed)
    E, = sample!(s, build(s), (ThermodynamicEnergy(s),); steps = 1_200_000)
    @info "two bosons on a ring, g = $g, $name moves" exact energy = estimate(E)
    @test agrees(estimate(E), exact)
end

# Two hard-core bosons on a ring of L = 4 at σ = 2λτ = 0.25 (L = 8√σ, four beads), against two
# free fermions with antiperiodic momenta: the exact energy of the full image sum of the
# two-body propagator, at every M. The hard core keeps the pair near the antipode x = ±L/2,
# which the relative coordinate passes in one link in five, and the two particles move apart
# by more than L/2 in 6·10⁻⁴ of the links: there only their own links tell which way the
# pair went (`link_geometry`), and the minimum images of the pair on each slice read some of
# those links through contact. What the reading leaves out has a weight below
# exp(-L²/(8σ)) = e⁻⁸ per link (docs/derivations.md §1); the transfer matrix of the sampled
# weight on the torus of (x₁, x₂), evaluated offline, puts the energy 1.4·10⁻⁴ below the
# exact one, against statistical errors of 3.9 and 4.0·10⁻³ here. With the reading from the
# minimum images on each slice the energy is 0.029 low, 7.5 and 7.2 errors; the worm chain
# mixes slower, so it runs twice as long.
@testset "Two hard-core bosons on a small hot ring, $name moves" for (name, build, seed, steps) in
    (("canonical", canonical_moves, 64, 6_000_000), ("worm", worm_moves, 65, 12_000_000))
    βh, Mh, Lh = 1.0, 4, 4.0
    exact = hard_rod_pair(0.0, βh, Lh).energy
    s = System(NoPotential(), HardRodInteraction(0); N = 2, M = Mh, β = βh, L = Lh, λ, dim = 1, seed)
    E, = sample!(s, build(s), (ThermodynamicEnergy(s),); steps)
    @info "two hard-core bosons on a small hot ring, $name moves" exact energy = estimate(E)
    @test agrees(estimate(E), exact)
end
