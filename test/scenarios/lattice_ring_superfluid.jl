# The local winding superfluid fraction of one particle on a ring with two lattice wells,
# against the exact finite-M profile of the transfer matrix (`winding_profile` in
# test/helpers/transfer_matrix.jl, docs/derivations.md §14). The ring is shorter than the
# thermal wavelength, so the paths wind, and the wells make the local fraction vary along it,
# by 14 % at M = 4 and 60 % at M = 16. At M = 4 every link has weight in its periodic images
# (L²/4λτ = 8), at M = 16 the longer links do. The lattice is a test-local potential built
# through the documented `AbstractPotential` interface.
using PIMC, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))
include(joinpath(@__DIR__, "..", "helpers", "transfer_matrix.jl"))
include(joinpath(@__DIR__, "..", "helpers", "replicas.jl"))

"""V(x) = -depth cos²(πx/a): wells of the given depth at the multiples of the period `a`."""
struct CosineLattice <: PIMC.AbstractPotential
    depth::Float64
    period::Float64
end

PIMC.potential(V::CosineLattice, x::AbstractVector{Float64}) = -V.depth * cospi(x[1] / V.period)^2
PIMC.check_dimension(::CosineLattice, dim::Int) =
    dim == 1 ? nothing : throw(ArgumentError("CosineLattice is one-dimensional, got dim = $dim"))

const L, λ, β, NBINS = 2.0, 0.5, 1.0, 8
const CASES = (
    (M = 4, lattice = CosineLattice(15.0, 1.0), moves = (Displace(0.5), Reshape(3))),
    (M = 16, lattice = CosineLattice(8.0, 1.0), moves = (Displace(0.5), Reshape(8))),
)
exact(c; n = 64) = winding_profile(x -> PIMC.potential(c.lattice, [x]), L, λ, β, c.M, NBINS; n)

@testset "The reference: free limit, grid convergence and a profile that varies" begin
    W², _ = free_boson_winding(β, L, λ, 1, 1)
    for M in (4, 16)
        free = winding_profile(x -> 0.0, L, λ, β, M, NBINS; n = 64)
        @test free.fraction ≈ L^2 * W² / (2λ * β) rtol = 1.0e-10
        @test free.profile ≈ fill(free.fraction, NBINS) rtol = 1.0e-10
    end
    for c in CASES
        coarse, fine = exact(c), exact(c; n = 96)
        @test coarse.fraction ≈ fine.fraction rtol = 1.0e-12
        @test coarse.profile ≈ fine.profile rtol = 1.0e-12
        @test maximum(coarse.profile) - minimum(coarse.profile) > 0.1
    end
end

# Independent chains give the errors of the bins, which the common winding correlates.
@testset "Local superfluid fraction in a lattice on a ring, M = $(c.M)" for c in CASES
    reference = exact(c)
    rows = replicas(1:32) do seed
        s = System(c.lattice; N = 1, c.M, β, L, λ, dim = 1, seed)
        (f,) = sample!(s, c.moves, (WindingSuperfluidFraction(s; nbins = NBINS),); thermalisation = 10_000, steps = 200_000)
        vcat(last(distribution(f)), estimate(f).mean)
    end
    @info "lattice ring, M = $(c.M), local superfluid fraction" reference.profile sampled = first(replica_estimates(rows)) largest_deviation(rows, vcat(reference.profile, reference.fraction))
    @test vanishes(rows, vcat(reference.profile, reference.fraction))
    # the test has the power to see the profile: a flat one at the global value is refused
    @test !vanishes(rows[:, 1:NBINS], fill(reference.fraction, NBINS))
end
