# Two bosons on a ring with the contact interaction g δ(x₁ - x₂), against the Bethe ansatz,
# and at g = Inf, the hard core `HardRodInteraction(0)`, against two free fermions with antiperiodic momenta (Bose-Fermi mapping)
# (`ring_pair_energy` in test/helpers/lieb_liniger.jl).
#
# Without an external potential the pair-product weight of two particles is their exact
# propagator over each time step, so the sampled distribution is the exact one at any M,
# except for what the pair action leaves out on the ring (docs/derivations.md §1, §18): the
# other images of the two particles' links and of contact, of weight below exp(-L²/(8σ)) =
# e⁻⁴⁰ per link here (σ = 2λτ = 0.05, L = 4), so the comparison is exact to far below the
# statistical error.
using PIMC, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))
include(joinpath(@__DIR__, "..", "helpers", "lieb_liniger.jl"))

const β, M, L, λ = 1.0, 20, 4.0, 0.5

@testset "Bethe ansatz: the free and the hard-core limits" begin
    # g → 0: ideal bosons on the ring, from the cycle sums of references.jl
    ks = [2π * m / L for m in -60:60]
    z(k) = sum(exp(-k * β * λ * q^2) for q in ks)
    ε(k) = k * sum(λ * q^2 * exp(-k * β * λ * q^2) for q in ks) / z(k)
    @test ring_pair_energy(1.0e-9, β, L) ≈ ideal_bosons(z, ε, 2)[1] rtol = 1.0e-6
    # g = Inf: two fermions with antiperiodic momenta, Z = (z(β)² - z(2β))/2
    @test ring_pair_energy(Inf, β, L) ≈ tonks_ring_energy(2, β, L) rtol = 1.0e-10
end

@testset "Two bosons on a ring, g = $g, $name moves" for g in (2.0, Inf), (name, build, seed) in
        (("canonical", canonical_moves, 61), ("worm", worm_moves, 62))
    exact = ring_pair_energy(g, β, L)
    U = isinf(g) ? HardRodInteraction(0) : LiebLinigerInteraction(g)
    s = System(NoPotential(), U; N = 2, M, β, L, λ, dim = 1, seed)
    E, = sample!(s, build(s), (ThermodynamicEnergy(s),); steps = 2_000_000)
    @info "two bosons on a ring, g = $g, $name moves" exact energy = estimate(E)
    @test agrees(estimate(E), exact)
end

# Four hard-core bosons on a ring against the Bose-Fermi mapping. For N > 2 the pair-product
# weight is not the exact propagator at finite τ (three particles within √σ of each other
# are weighted by the product of their pair factors, not by the determinant of free
# propagators), so this compares with the continuum and is not exact: with 3·10⁷ steps the
# deviation measured at L = 10, β = 1 is -0.009 ± 0.003 at τ = 0.25 and 0.002 ± 0.005 at
# τ = 0.1, the time step used here, against a statistical error of about 0.013. The only
# exchanges open to a hard core in one dimension move every particle to its neighbour round
# the ring. They carry a relative weight of 10⁻⁶ in the exact partition function and shift
# its energy by 2·10⁻⁵ (from the fermions with periodic and antiperiodic momenta), so
# whether the moves reach them does not matter at this precision.
@testset "Four hard-core bosons on a ring against Bose-Fermi mapping (τ = 0.1, not exact)" begin
    N, L4, M4 = 4, 10.0, 10
    exact = tonks_ring_energy(N, β, L4)
    s = System(NoPotential(), HardRodInteraction(0); N, M = M4, β, L = L4, λ, dim = 1, seed = 63)
    E, = sample!(s, canonical_moves(s), (ThermodynamicEnergy(s),); steps = 4_000_000)
    @info "four hard-core bosons on a ring" exact energy = estimate(E)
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
# exact one, against statistical errors of 2.5 and 3.3·10⁻³ here. With the reading from the
# minimum images on each slice the energy is 0.029 low.
@testset "Two hard-core bosons on a small hot ring, $name moves" for (name, build, seed) in
    (("canonical", canonical_moves, 64), ("worm", worm_moves, 65))
    βh, Mh, Lh = 1.0, 4, 4.0
    exact = tonks_ring_energy(2, βh, Lh)
    s = System(NoPotential(), HardRodInteraction(0); N = 2, M = Mh, β = βh, L = Lh, λ, dim = 1, seed)
    E, = sample!(s, build(s), (ThermodynamicEnergy(s),); steps = 16_000_000)
    @info "two hard-core bosons on a small hot ring, $name moves" exact energy = estimate(E)
    @test agrees(estimate(E), exact)
end
