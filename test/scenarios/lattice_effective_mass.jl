# The low-temperature winding fraction of one particle in a periodic potential equals the
# curvature mass of its lowest band. Both references use the exact finite-M transfer matrix.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "transfer_matrix.jl"))
include(joinpath(@__DIR__, "..", "helpers", "cosine_lattice.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))

@testset "The low-temperature lattice fraction is the inverse effective mass" begin
    β, L, λ, M, n = 8.0, 1.0, 0.5, 64, 64
    τ = β / M
    V = CosineLattice(30.0, L)
    profile = winding_profile(x -> PathIntegralMonteCarlo.potential(V, [x]), L, λ, β, M, 1, 1; n)
    profile_fine = winding_profile(x -> PathIntegralMonteCarlo.potential(V, [x]), L, λ, β, M, 1, 1; n = 96)
    mass = band_effective_mass_ratio(V, L, λ, τ; n)
    mass_fine = band_effective_mass_ratio(V, L, λ, τ; n = 96)
    free_mass = band_effective_mass_ratio(_ -> 0.0, L, λ, τ; n)
    s = System(V; N = 1, M, β, L, λ, dim = 1, seed = 61)
    f = sample!(s, (Displace(0.5), Reshape(32)), (WindingSuperfluidFraction(s),); thermalisation = 50_000, steps = 300_000)[1]
    @info "lattice winding fraction and effective mass" profile = profile.fraction inverse_mass = mass sampled = estimate(f)
    @test free_mass ≈ 1 rtol = 1.0e-10
    @test profile.fraction ≈ profile_fine.fraction rtol = 1.0e-10
    @test mass ≈ mass_fine rtol = 1.0e-10
    @test profile.fraction ≈ mass rtol = 1.0e-8
    @test agrees(estimate(f), mass)
    @test !agrees(estimate(f), 1.0)
    @test abs(profile.fraction - 1) > 0.1
end
