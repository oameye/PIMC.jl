# The local winding superfluid fraction of ideal bosons on a ring with two lattice wells,
# against the exact finite-M profile of the transfer matrix and the cycle expansion
# (`winding_profile` in test/helpers/transfer_matrix.jl, docs/derivations.md §14). The ring
# is shorter than the thermal wavelength, so the paths wind, and the wells make the local
# fraction vary along it, by 14 % for one particle at M = 4 and 60 % at M = 16. At M = 4
# every link has weight in its periodic images (L²/4λτ = 8), at M = 16 the longer links do.
# Three bosons exchange, so links of several particles share a bin: only there does the
# profile depend on which link is assigned to which bead. In the grand-canonical ensemble
# the profile weights the particle numbers by P(N), with their weight and density summed
# (`grand_canonical_winding_profile`). The lattice is a test-local potential built
# through the documented `AbstractPotential` interface.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))
include(joinpath(@__DIR__, "..", "helpers", "transfer_matrix.jl"))
include(joinpath(@__DIR__, "..", "helpers", "replicas.jl"))
include(joinpath(@__DIR__, "..", "helpers", "cosine_lattice.jl"))

const L, λ, β, NBINS = 2.0, 0.5, 1.0, 8
const CASES = (
    (N = 1, M = 4, lattice = CosineLattice(15.0, 1.0), moves = (Displace(0.5), Reshape(3)), steps = 80_000),
    (N = 1, M = 16, lattice = CosineLattice(8.0, 1.0), moves = (Displace(0.5), Reshape(8)), steps = 60_000),
    (N = 3, M = 16, lattice = CosineLattice(8.0, 1.0), moves = (Displace(0.5), Reshape(8), Permute(8)), steps = 60_000),
)
exact(c; n = 64) = winding_profile(x -> PathIntegralMonteCarlo.potential(c.lattice, [x]), L, λ, β, c.M, c.N, NBINS; n)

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

@testset "Takahashi-Imada local winding profile at coarse links" begin
    lattice = CosineLattice(15.0, 1.0)
    profiles = [
        winding_profile(lattice, L, λ, β, M, 1, NBINS; n = 128, action = TakahashiImada()) for M in (32, 64, 128)
    ]
    profile_steps = [maximum(abs.(profiles[i].profile .- profiles[i + 1].profile)) for i in 1:2]
    fraction_steps = [abs(profiles[i].fraction - profiles[i + 1].fraction) for i in 1:2]
    @info "Takahashi-Imada winding refinement" profile_ratio = profile_steps[1] / profile_steps[2] fraction_ratio = fraction_steps[1] / fraction_steps[2]
    @test 3.8 < profile_steps[1] / profile_steps[2] < 4.3
    @test 14 < fraction_steps[1] / fraction_steps[2] < 17
    profile_grid = winding_profile(lattice, L, λ, β, 64, 1, NBINS; n = 256, action = TakahashiImada())
    @test maximum(abs.(profile_grid.profile .- profiles[2].profile)) < 3.0e-4

    c = CASES[1]
    reference_coarse = winding_profile(c.lattice, L, λ, β, c.M, c.N, NBINS; n = 256, action = TakahashiImada())
    reference = winding_profile(c.lattice, L, λ, β, c.M, c.N, NBINS; n = 512, action = TakahashiImada())
    @test maximum(abs.(reference_coarse.profile .- reference.profile)) < 1.0e-4
    rows = replicas(1:24) do seed
        s = System(c.lattice; c.N, c.M, β, L, λ, dim = 1, action = TakahashiImada(), seed)
        (f,) = sample!(s, c.moves, (WindingSuperfluidFraction(s, Cells(NBINS)),); thermalisation = 10_000, steps = 70_000)
        vcat(distribution(f).mean, estimate(f).mean)
    end
    @info "Takahashi-Imada local winding profile" reference.profile sampled = first(replica_estimates(rows)) largest_deviation(rows, vcat(reference.profile, reference.fraction))
    @test vanishes(rows, vcat(reference.profile, reference.fraction))
    @test !vanishes(rows, vcat(exact(c).profile, exact(c).fraction))
end

# Independent chains give the errors of the bins, which the common winding correlates.
@testset "Local superfluid fraction in a lattice on a ring, N = $(c.N), M = $(c.M)" for c in CASES
    reference = exact(c)
    rows = replicas(1:32) do seed
        s = System(c.lattice; c.N, c.M, β, L, λ, dim = 1, seed)
        (f,) = sample!(s, c.moves, (WindingSuperfluidFraction(s, Cells(NBINS)),); thermalisation = 10_000, c.steps)
        vcat(distribution(f).mean, estimate(f).mean)
    end
    @info "lattice ring, N = $(c.N), M = $(c.M), local superfluid fraction" reference.profile sampled = first(replica_estimates(rows)) largest_deviation(rows, vcat(reference.profile, reference.fraction))
    @test vanishes(rows, vcat(reference.profile, reference.fraction))
    # the test has the power to see the profile: a flat one at the global value is refused
    @test !vanishes(rows[:, 1:NBINS], fill(reference.fraction, NBINS))
end

# Grand-canonical ideal bosons on the same ring (docs/derivations.md §12.9): the local
# fraction is the ratio of the superfluid weight and the bead density summed over the
# samples, so each particle number enters both with P(N) and its own weight and density.
# At β = 1/2 the canonical fractions of N = 1, 2, 3 are 0.24, 0.44 and 0.57, so this ratio
# lies 0.05 to 0.09 above the P(N)-weighted mean of the canonical profiles and fractions,
# the per-sample average, which the sampled profile must refuse. At μ = -5.2 every
# population of N = 0..3 is at least 0.14.
const GRAND = (M = 16, β = 0.5, μ = -5.2, capacity = 3, lattice = CosineLattice(8.0, 1.0))
lattice(x) = PathIntegralMonteCarlo.potential(GRAND.lattice, [x])
exact_grand_canonical(V, capacity; n = 64) =
    grand_canonical_winding_profile(V, L, λ, GRAND.β, GRAND.M, GRAND.μ, capacity, NBINS; n)
exact_canonical(N) = winding_profile(lattice, L, λ, GRAND.β, GRAND.M, N, NBINS; n = 64)

"""The per-sample average: canonical profiles and fractions weighted by P(N) over N ≥ 1."""
function per_sample_average(reference)
    canonical = [exact_canonical(m) for m in 1:GRAND.capacity]
    P = reference.P[2:end] ./ sum(reference.P[2:end])
    return sum(P[m] .* canonical[m].profile for m in 1:GRAND.capacity), sum(P[m] * canonical[m].fraction for m in 1:GRAND.capacity)
end

# Self-checks of the reference: identities and limits it must satisfy, without sampling.
@testset "The grand-canonical reference: free limit, one particle, sum rule and grid convergence" begin
    free = exact_grand_canonical(x -> 0.0, GRAND.capacity)
    W² = [first(free_boson_winding(GRAND.β, L, λ, 1, m)) for m in 1:GRAND.capacity]
    @test free.fraction ≈ L^2 * sum(free.P[2:end] .* W²) / (2λ * GRAND.β * sum(m * free.P[m + 1] for m in 1:GRAND.capacity)) rtol = 1.0e-10
    @test free.profile ≈ fill(free.fraction, NBINS) rtol = 1.0e-10
    # a capacity of one leaves the empty system, which adds nothing, and one particle
    one = exact_grand_canonical(lattice, 1)
    @test one.fraction ≈ exact_canonical(1).fraction rtol = 1.0e-12
    @test one.profile ≈ exact_canonical(1).profile rtol = 1.0e-12
    # the global fraction is L²⟨W²⟩/(2λβ⟨N⟩), the N-weighted mean of the canonical fractions
    reference, fine = exact_grand_canonical(lattice, GRAND.capacity), exact_grand_canonical(lattice, GRAND.capacity; n = 96)
    canonical = [exact_canonical(m).fraction for m in 1:GRAND.capacity]
    @test reference.fraction ≈ sum(m * reference.P[m + 1] * canonical[m] for m in 1:GRAND.capacity) /
        sum(m * reference.P[m + 1] for m in 1:GRAND.capacity) rtol = 1.0e-12
    @test reference.fraction ≈ fine.fraction rtol = 1.0e-12
    @test reference.profile ≈ fine.profile rtol = 1.0e-12
    @test minimum(reference.P) > 0.13
    @test maximum(reference.profile) - minimum(reference.profile) > 0.1
    profile, fraction = per_sample_average(reference)
    @test minimum(reference.profile .- profile) > 0.04 && reference.fraction - fraction > 0.05
end

@testset "Local superfluid fraction in a lattice on a ring, grand-canonical, M = $(GRAND.M)" begin
    reference = exact_grand_canonical(lattice, GRAND.capacity)
    rows = replicas(1:24) do seed
        s = System(GRAND.lattice; N = 1, GRAND.M, GRAND.β, L, λ, dim = 1, seed, ensemble = GrandCanonical(GRAND.μ; GRAND.capacity))
        moves = (Displace(0.5), Reshape(8), OpenClose(8; sector_weight = 0.3), AdvanceRecede(4), Swap(8))
        (f,) = sample!(s, moves, (WindingSuperfluidFraction(s, Cells(NBINS)),); thermalisation = 10_000, steps = 260_000)
        vcat(distribution(f).mean, estimate(f).mean)
    end
    profile, fraction = per_sample_average(reference)
    @info "lattice ring, grand-canonical, local superfluid fraction" reference.P reference.profile sampled = first(replica_estimates(rows)) largest_deviation(rows, vcat(reference.profile, reference.fraction)) per_sample = largest_deviation(rows, vcat(profile, fraction))
    @test vanishes(rows, vcat(reference.profile, reference.fraction))
    @test !vanishes(rows[:, 1:NBINS], fill(reference.fraction, NBINS))
    # the ratio of the sums, not the P(N)-weighted mean of the canonical profiles
    @test !vanishes(rows[:, 1:NBINS], profile)
    @test !vanishes(rows[:, end:end], fill(fraction, 1))
end
