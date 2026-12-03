# Two particles on a ring bound by a harmonic pair potential of their minimum-image
# separation, against the exact finite-M result of the transfer matrix on the torus of
# (x₁, x₂) (test/helpers/transfer_matrix.jl). The closed forms of references.jl do not cover
# this: the centre of mass moves freely around the ring and the potential sees the nearest
# image. A link cannot reach half the ring, erfc(L/(4√(λτ))) = 10⁻¹⁰, so only its nearest
# image contributes.
using PIMC, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))
include(joinpath(@__DIR__, "..", "helpers", "transfer_matrix.jl"))

const κ, β, M, L, λ = 4.0, 1.0, 10, 4.0, 0.5
const GRID = 48
exact_pair(; bosons, n = GRID) = pair_on_ring(x -> 0.0, r -> κ * r^2 / 2, L, λ, β / M, M; n, bosons)
const EXACT = (distinguishable = exact_pair(; bosons = false), bosons = exact_pair(; bosons = true))

# The minimum-image separation has a kink at half the ring, where the pair weight is
# exp(-βκL²/8) = 3·10⁻⁴, so the grid sums converge only to second order there. On the grid
# used the remaining error is below 10⁻⁴, a tenth of the statistical errors below.
@testset "Reference converges in the grid" begin
    coarse, fine = exact_pair(; bosons = true, n = 40), EXACT.bosons
    @test coarse.energy ≈ fine.energy atol = 1.0e-5
    @test coarse.r2 ≈ fine.r2 atol = 5.0e-5
    @test coarse.exchange ≈ fine.exchange atol = 5.0e-5
end

@testset "Harmonic pair on a ring, distinguishable" begin
    exact = EXACT.distinguishable
    s = System(NoPotential(), HarmonicInteraction(κ); N = 2, M, β, L, λ, dim = 1, seed = 43)
    E, G = sample!(s, (Displace(1.0), Reshape(5)), (ThermodynamicEnergy(s), PairDistance(s)); steps = 1_000_000)
    @info "harmonic pair on a ring, distinguishable" exact energy = estimate(E) r2 = estimate(G)
    @test agrees(estimate(E), exact.energy)
    @test agrees(estimate(G), exact.r2)
end

@testset "Harmonic pair on a ring, bosons, $name moves" for (name, build, seed) in
    (("canonical", canonical_moves, 44), ("worm", worm_moves, 45))
    exact = EXACT.bosons
    s = System(NoPotential(), HarmonicInteraction(κ); N = 2, M, β, L, λ, dim = 1, seed)
    E, G, C = sample!(
        s, build(s), (ThermodynamicEnergy(s), PairDistance(s), PermutationCycles(s)); steps = 1_000_000,
    )
    @info "harmonic pair on a ring, bosons, $name moves" exact energy = estimate(E) r2 = estimate(G) exchange = estimate(C)
    @test agrees(estimate(E), exact.energy)
    @test agrees(estimate(G), exact.r2)
    @test agrees(estimate(C), exact.exchange)
end
