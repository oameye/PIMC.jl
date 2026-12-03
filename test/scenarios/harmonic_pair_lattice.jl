# Two particles bound by a harmonic pair potential in a one-dimensional periodic cosine
# lattice, against the exact finite-M result of the transfer matrix on the torus of (x₁, x₂)
# (test/helpers/transfer_matrix.jl). This is the interacting system in a lattice: the pair
# action and the one-body potential act together, for distinguishable particles and for
# bosons with both default move sets. The lattice is a test-local potential built only
# through the documented `AbstractPotential` interface, which this file also exercises.
# The ring holds four whole periods, and a link cannot reach half the ring,
# erfc(L/(4√(λτ))) = 10⁻¹⁰, so only its nearest image contributes.
using PIMC, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))
include(joinpath(@__DIR__, "..", "helpers", "transfer_matrix.jl"))

"""V(x) = -depth cos²(πx/a): wells of the given depth at the multiples of the period `a`."""
struct CosineLattice <: PIMC.AbstractPotential
    depth::Float64
    period::Float64
end

PIMC.potential(V::CosineLattice, x::AbstractVector{Float64}) = -V.depth * cospi(x[1] / V.period)^2
# x·∇V with dV/dx = (π depth/a) sin(2πx/a)
PIMC.virial(V::CosineLattice, x::AbstractVector{Float64}) = x[1] * π * V.depth / V.period * sinpi(2 * x[1] / V.period)
PIMC.check_dimension(::CosineLattice, dim::Int) =
    dim == 1 ? nothing : throw(ArgumentError("CosineLattice is one-dimensional, got dim = $dim"))

const LATTICE = CosineLattice(6.0, 1.0)
const κ, β, M, L, λ = 4.0, 1.0, 10, 4.0, 0.5
const GRID = 48
exact_pair(; bosons, n = GRID) =
    pair_on_ring(x -> PIMC.potential(LATTICE, [x]), r -> κ * r^2 / 2, L, λ, β / M, M; n, bosons)
const EXACT = (distinguishable = exact_pair(; bosons = false), bosons = exact_pair(; bosons = true))

@testset "The test-local lattice is a potential" begin
    @test_throws ArgumentError System(LATTICE; N = 1, M, β, L, λ, dim = 2)
    s = System(LATTICE; N = 1, M, β, L, λ, dim = 1)
    @test nparticles(s) == 1
end

# The minimum-image separation has a kink at half the ring, where the pair weight is
# exp(-βκL²/8) = 3·10⁻⁴, so the grid sums converge only to second order there. On the grid
# used the remaining error is about 10⁻⁴ in ⟨r²⟩, a twentieth of its statistical error below.
@testset "Reference converges in the grid" begin
    for bosons in (false, true)
        coarse, fine = exact_pair(; bosons, n = 40), bosons ? EXACT.bosons : EXACT.distinguishable
        @test coarse.energy ≈ fine.energy atol = 5.0e-5
        @test coarse.r2 ≈ fine.r2 atol = 1.0e-4
        @test coarse.exchange ≈ fine.exchange atol = 5.0e-5
    end
end

# The lattice must change what is measured: against the pair without it, the energy moves
# by several units and ⟨r²⟩ by many statistical errors.
@testset "The lattice is visible in the reference" begin
    free = pair_on_ring(x -> 0.0, r -> κ * r^2 / 2, L, λ, β / M, M; n = GRID, bosons = false)
    lattice = EXACT.distinguishable
    @test lattice.energy < free.energy - 3
    @test lattice.r2 < free.r2 - 0.01
end

@testset "Harmonic pair in a lattice, distinguishable" begin
    exact = EXACT.distinguishable
    s = System(LATTICE, HarmonicInteraction(κ); N = 2, M, β, L, λ, dim = 1, seed = 46)
    E, G = sample!(s, (Displace(1.0), Reshape(5)), (ThermodynamicEnergy(s), PairDistance(s)); steps = 1_000_000)
    @info "harmonic pair in a lattice, distinguishable" exact energy = estimate(E) r2 = estimate(G)
    @test agrees(estimate(E), exact.energy)
    @test agrees(estimate(G), exact.r2)
end

@testset "Harmonic pair in a lattice, bosons, $name moves" for (name, build, seed) in
    (("canonical", canonical_moves, 47), ("worm", worm_moves, 48))
    exact = EXACT.bosons
    s = System(LATTICE, HarmonicInteraction(κ); N = 2, M, β, L, λ, dim = 1, seed)
    E, G, C = sample!(
        s, build(s), (ThermodynamicEnergy(s), PairDistance(s), PermutationCycles(s)); steps = 1_000_000,
    )
    @info "harmonic pair in a lattice, bosons, $name moves" exact energy = estimate(E) r2 = estimate(G) exchange = estimate(C)
    @test agrees(estimate(E), exact.energy)
    @test agrees(estimate(G), exact.r2)
    @test agrees(estimate(C), exact.exchange)
end
