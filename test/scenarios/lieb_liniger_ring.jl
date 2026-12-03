# Two bosons on a ring with the contact interaction g δ(x₁ - x₂), against the Bethe ansatz,
# and at g = Inf against two free fermions with antiperiodic momenta (Bose-Fermi mapping)
# (`ring_pair_energy` in test/helpers/lieb_liniger.jl).
#
# Without an external potential the pair-product weight of two particles is their exact
# propagator over each time step, so the sampled distribution is the exact one at any M,
# except for what the pair action leaves out on the ring (docs/derivations.md §18): the image
# of the relative link other than the nearest, and the images of the δ at x = ±L. Both need
# a relative link of length L/2, of relative weight below exp(-L²/(16σ)) = e⁻²⁰ per link
# here (σ = 2λτ = 0.05, L = 4), so below 10⁻⁷ over the N M = 40 links: the comparison is
# exact to far below the statistical error. The ring is small enough that the relative
# coordinate crosses the antipode x = ±L/2 often, so the nearest-image relative link is
# exercised as well as contact.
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
    s = System(NoPotential(), LiebLinigerInteraction(g); N = 2, M, β, L, λ, dim = 1, seed)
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
    s = System(NoPotential(), LiebLinigerInteraction(Inf); N, M = M4, β, L = L4, λ, dim = 1, seed = 63)
    E, = sample!(s, canonical_moves(s), (ThermodynamicEnergy(s),); steps = 4_000_000)
    @info "four hard-core bosons on a ring" exact energy = estimate(E)
    @test agrees(estimate(E), exact)
end

# Two hard-core bosons on a ring of two link lengths (L = 2, σ = 2λτ = 0.25): a relative link
# passes the antipode often and reaches half the ring with weight e⁻¹, so the nearest-image
# argument of the tests above does not hold and the reference is the exact transfer matrix
# of the sampled weight on the torus of (x₁, x₂) (`tonks_pair_on_ring`). A link past the
# antipode must be read as one link on one side of contact; read through the minimum image
# of its far end it would cross contact and have zero weight.
@testset "Two hard-core bosons on a small hot ring, $name moves" for (name, build, seed) in
    (("canonical", canonical_moves, 64), ("worm", worm_moves, 65))
    βh, Mh, Lh = 1.0, 4, 2.0
    exact = tonks_pair_on_ring(βh, Mh, Lh; λ, n = 24)
    @test exact ≈ tonks_pair_on_ring(βh, Mh, Lh; λ, n = 16) atol = 1.0e-4
    s = System(NoPotential(), LiebLinigerInteraction(Inf); N = 2, M = Mh, β = βh, L = Lh, λ, dim = 1, seed)
    E, = sample!(s, build(s), (ThermodynamicEnergy(s),); steps = 2_000_000)
    @info "two hard-core bosons on a small hot ring, $name moves" exact energy = estimate(E)
    @test agrees(estimate(E), exact)
end
