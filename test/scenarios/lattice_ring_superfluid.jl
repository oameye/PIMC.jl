# The local winding superfluid fraction of ideal bosons on a ring with two lattice wells,
# against the exact finite-M profile of the transfer matrix and the cycle expansion
# (`winding_profile` in test/helpers/transfer_matrix.jl, docs/derivations.md §14). The ring
# is shorter than the thermal wavelength, so the paths wind, and the wells make the local
# fraction vary along it, by 14 % for one particle at M = 4 and 60 % at M = 16. At M = 4
# every link has weight in its periodic images (L²/4λτ = 8), at M = 16 the longer links do.
# Three bosons exchange, so links of several particles share a bin: only there does the
# profile depend on which link is assigned to which bead. The lattice is a test-local potential built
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
    (N = 1, M = 4, lattice = CosineLattice(15.0, 1.0), moves = (Displace(0.5), Reshape(3))),
    (N = 1, M = 16, lattice = CosineLattice(8.0, 1.0), moves = (Displace(0.5), Reshape(8))),
    (N = 3, M = 16, lattice = CosineLattice(8.0, 1.0), moves = (Displace(0.5), Reshape(8), Permute(8))),
)
exact(c; n = 64) = winding_profile(x -> PIMC.potential(c.lattice, [x]), L, λ, β, c.M, c.N, NBINS; n)

@testset "The reference: free limit, grid convergence and a profile that varies" begin
    for N in 1:3, M in (4, 16)
        W², _ = free_boson_winding(β, L, λ, 1, N)
        free = winding_profile(x -> 0.0, L, λ, β, M, N, NBINS; n = 64)
        @test free.fraction ≈ L^2 * W² / (2λ * β * N) rtol = 1.0e-10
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
@testset "Local superfluid fraction in a lattice on a ring, N = $(c.N), M = $(c.M)" for c in CASES
    reference = exact(c)
    rows = replicas(1:32) do seed
        s = System(c.lattice; c.N, c.M, β, L, λ, dim = 1, seed)
        (f,) = sample!(s, c.moves, (WindingSuperfluidFraction(s; nbins = NBINS),); thermalisation = 10_000, steps = 200_000)
        vcat(last(distribution(f)), estimate(f).mean)
    end
    @info "lattice ring, N = $(c.N), M = $(c.M), local superfluid fraction" reference.profile sampled = first(replica_estimates(rows)) largest_deviation(rows, vcat(reference.profile, reference.fraction))
    @test vanishes(rows, vcat(reference.profile, reference.fraction))
    # the test has the power to see the profile: a flat one at the global value is refused
    @test !vanishes(rows[:, 1:NBINS], fill(reference.fraction, NBINS))
end
