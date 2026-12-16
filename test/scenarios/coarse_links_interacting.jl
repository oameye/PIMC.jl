# Interacting particles on a ring so short against a time step that the periodic images of
# every link carry weight (docs/derivations.md §1), against the exact transfer matrix of the
# sampled weight: image-summed links, and the pair and external potentials of the wrapped
# positions. The pair action of `HarmonicInteraction` is a function of the minimum-image separation
# on each slice, so it does not depend on the image a link takes, and the pair distance is an
# equal-time quantity; neither needs an average over the images (§1, §9, §11).
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))
include(joinpath(@__DIR__, "..", "helpers", "transfer_matrix.jl"))

const L, λ, M = 2.0, 0.5, 4

# A pair on the ring without a trap, β = 1: a link reaches half way round the ring with
# probability 0.05, and the pair potential κr²/2 of the minimum-image separation has its
# cusp at r = L/2 inside the sampled region (`pair_on_ring` extrapolates the grid).
worm_exchange(s) = (OpenClose(2; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(3), Displace(0.5))

@testset "Harmonic pair on a ring with coarse links, $name" for (name, bosons, build, seed) in (
        ("distinguishable", false, s -> (Displace(0.5), Reshape(3)), 51),
        ("bosons, Permute", true, s -> (Displace(0.5), Reshape(3), Permute(2)), 52),
        ("bosons, worm", true, worm_exchange, 53),
    )
    β, κ = 1.0, 1.0
    s = System(NoPotential(), HarmonicInteraction(κ); N = 2, M, β, L, λ, dim = 1, seed)
    E, G, C = sample!(s, build(s), (ThermodynamicEnergy(s), PairDistance(s), PermutationCycles(s)); steps = 1_500_000)
    exact = pair_on_ring(x -> 0.0, r -> κ * r^2 / 2, L, λ, β / M, M; n = 32, bosons)
    @info "harmonic pair, coarse links, $name" exact energy = estimate(E) r2 = estimate(G) exchange = estimate(C)
    @test agrees(estimate(E), exact.energy)
    @test agrees(estimate(G), exact.r2)
    bosons && @test agrees(estimate(C), exact.exchange)
end

# A stiff trap on a ring of L = 3.4 at β = 16 with eight beads: the half side is six cloud
# sizes (0.281), so the density vanishes at the faces as the virial estimator needs, while
# the thermal length of a link is 1.41 and its other images carry weight. The virial of such
# a link falls short of its squared length; without that correction the virial estimator
# reads 0.498 for one particle against the exact 0.3500, 35 errors of the run below. The pair
# separations are their minimum images.
@testset "Trapped particles on a ring with coarse links, $name" for (name, N, bosons, build, seed) in (
        ("one particle", 1, false, s -> (Displace(0.2), Reshape(3)), 54),
        ("pair, distinguishable", 2, false, s -> (Displace(0.2), Reshape(3)), 55),
        ("pair, bosons", 2, true, s -> (Displace(0.2), Reshape(3), Permute(2)), 56),
    )
    β, k, κ, L, M = 16.0, 40.0, 1.0, 3.4, 8
    V(x) = k * x^2 / 2
    s = System(HarmonicTrap(k), HarmonicInteraction(κ); N, M, β, L, λ, dim = 1, seed)
    observables = N == 1 ? (ThermodynamicEnergy(s), VirialEnergy(s)) :
        (ThermodynamicEnergy(s), VirialEnergy(s), PairDistance(s), PermutationCycles(s))
    results = sample!(s, build(s), observables; steps = 600_000)
    E, Ev = results
    # the pair reference is a dense n² × n² matrix, so its cost grows as n⁶: at n = 32 the
    # energy is converged to 2·10⁻⁸ (0.70016948 against 0.70016950 at n = 48)
    exact = N == 1 ? transfer_matrix(x -> V(x[1]), L, λ, β / M, M; n = 64, dim = 1) :
        pair_on_ring(V, r -> κ * r^2 / 2, L, λ, β / M, M; n = 32, bosons)
    @info "trapped, coarse links, $name" exact thermodynamic = estimate(E) virial = estimate(Ev)
    @test agrees(estimate(E), exact.energy)
    @test agrees(estimate(Ev), exact.energy)
    N == 1 && @test !agrees(estimate(Ev), 0.498)
    if N == 2
        G, C = results[3], results[4]
        @info "trapped pair, coarse links, $name" exact.r2 r2 = estimate(G) exact.exchange exchange = estimate(C)
        @test agrees(estimate(G), exact.r2)
        bosons && @test agrees(estimate(C), exact.exchange)
    end
end

@testset "Winding superfluid fraction with an interacting pair" begin
    β, L, λ, M, N, κ = 1.0, 2.0, 0.5, 4, 2, 30.0
    V(x) = 0.0
    U(r) = κ * r^2 / 2
    exact_winding2 = pair_winding_on_ring(V, U, L, λ, β / M, M, 12)
    coarse_winding2 = pair_winding_on_ring(V, U, L, λ, β / M, M, 8)
    free_winding2 = 2 * first(free_boson_winding(β, L, λ, 1, 1))
    reference_free_winding2 = pair_winding_on_ring(V, r -> 0.0, L, λ, β / M, M, 12)
    exact = L^2 * exact_winding2 / (2 * λ * β * N)
    free = L^2 * free_winding2 / (2 * λ * β * N)
    # the error of the fraction is 0.015, which puts the ideal fraction 11 errors away
    s = System(NoPotential(), HarmonicInteraction(κ); N, M, β, L, λ, dim = 1, seed = 57)
    f = sample!(s, (Displace(0.5), Reshape(3)), (WindingSuperfluidFraction(s),); thermalisation = 50_000, steps = 300_000)[1]
    @info "interacting pair on a ring, winding superfluid fraction" exact_winding2 coarse_winding2 ideal_winding2 = free_winding2 exact_fraction = exact sampled = estimate(f) ideal_fraction = free
    @test abs(exact_winding2 - coarse_winding2) < 1.0e-5
    @test reference_free_winding2 ≈ free_winding2 atol = 1.0e-10
    @test abs(exact_winding2 - free_winding2) > 0.05
    @test agrees(estimate(f), exact)
    @test !agrees(estimate(f), free)
end
