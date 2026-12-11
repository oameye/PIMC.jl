# The Luttinger parameter of hard points (the Tonks gas, HardRodInteraction(0)) on a ring in the
# grand-canonical ensemble, from the zero-mode distributions of N and W (docs/derivations.md
# §22), against the exact distributions of free fermions (`hard_point_zero_modes`).
#
# β = 1.7, L = 3, μ = 4.5: ⟨N⟩ = 2.9, P(N) = 0.11, 0.86, 0.03 for N = 2, 3, 4 and P(W) on
# 0, ±1, ±2 = 0.54, 0.21, 0.015. The distribution of N is narrow, ⟨δN²⟩ = 0.13, so the moment
# form π√(⟨W²⟩⟨δN²⟩) is 0.84 and not K = 1. The zero-mode form itself is a low-temperature
# approximation: the fit of the exact distributions at this size is 0.987, 1.3 % below the
# exact K = 1, and that fit is the reference of the sampled K. The pair product of the hard-point
# action is not exact for N > 2, so the sampled K carries an error of order τ; at τ = 0.05
# it was measured offline against the exact fit (see the comment at the comparison).
using PIMC, Test
include(joinpath(@__DIR__, "..", "helpers", "calibration.jl"))
include(joinpath(@__DIR__, "..", "helpers", "replicas.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))
include(joinpath(@__DIR__, "..", "helpers", "luttinger.jl"))

const β, L, μ, λ, M, capacity, wmax = 1.7, 3.0, 4.5, 0.5, 34, 10, 6

@testset "The exact distributions give K = 1 to the accuracy of the zero-mode form" begin
    exact = hard_point_zero_modes(β, L, μ; capacity, wmax)
    @test sum(exact.pN) ≈ 1 && sum(exact.pW) ≈ 1
    a = discrete_gaussian_fit(exact.N, exact.pN; shifted = true).a
    b = discrete_gaussian_fit(exact.W, exact.pW; shifted = false).a
    @test π / (2 * sqrt(a * b)) ≈ 1 atol = 0.02
    variance = sum(exact.pN .* exact.N .^ 2) - sum(exact.pN .* exact.N)^2
    @test abs(π * sqrt(sum(exact.pW .* exact.W .^ 2) * variance) - 1) > 0.1
end

# Eight chains of 1.5·10⁶ steps. The pulls of K are over the spread of the chains; the mean
# error of `luttinger_parameter` is compared with that spread, which a naive error of 3·10⁵
# independent samples would not match: the effective sample size of N is about 3·10⁴.
@testset "Tonks gas on a ring: K from the zero modes, M = $M" begin
    exact = hard_point_zero_modes(β, L, μ; capacity, wmax)
    a = discrete_gaussian_fit(exact.N, exact.pN; shifted = true).a
    b = discrete_gaussian_fit(exact.W, exact.pW; shifted = false).a
    reference = π / (2 * sqrt(a * b))
    rows = replicas(1:8) do seed
        s = System(NoPotential(), HardRodInteraction(0.0); N = 3, M, β, L, λ, dim = 1, seed, ensemble = GrandCanonical(μ; capacity))
        n, w = ParticleNumber(s), WindingNumber(s; wmax)
        sample!(s, worm_moves(s), (n, w); thermalisation = 100_000, steps = 1_500_000)
        P = distribution(n).mean
        variance = sum(P .* (0:capacity) .^ 2) - sum(P .* (0:capacity))^2
        K = luttinger_parameter(n, w)
        [K.mean, K.error, π * sqrt(estimate(w).mean * variance)]
    end
    mean, error = replica_estimates(rows)
    @info "Tonks gas on a ring, K from the zero modes" reference K = (mean[1], error[1]) jackknife_error = mean[2] moment_form = (mean[3], error[3])
    @test vanishes(rows[:, 1:1], reference)
    @test 0.5 < mean[2] / (error[1] * sqrt(size(rows, 1))) < 2
    # the moment form of the same runs is 0.84, 50 standard errors from the fit
    @test !vanishes(rows[:, 3:3], reference; nσ = 6)
    @test !vanishes(rows[:, 3:3], 1.0; nσ = 6)
end

@testset "Input the function refuses" begin
    steps = 4_000
    canonical = System(NoPotential(), HardRodInteraction(0.0); N = 3, M, β, L, λ, dim = 1, seed = 1)
    n, w = ParticleNumber(canonical), WindingNumber(canonical)
    sample!(canonical, canonical_moves(canonical), (n, w); thermalisation = 1_000, steps, every = 1)
    @test_throws ArgumentError luttinger_parameter(n, w)   # N is a constant

    planar = System(NoPotential(); N = 3, M = 8, β = 1.0, L, λ, dim = 2, seed = 1, ensemble = GrandCanonical(μ; capacity))
    n, w = ParticleNumber(planar), WindingNumber(planar)
    @test_throws ArgumentError luttinger_parameter(n, w)

    s = System(NoPotential(), HardRodInteraction(0.0); N = 3, M, β, L, λ, dim = 1, seed = 2, ensemble = GrandCanonical(μ; capacity))
    moves = worm_moves(s)
    n, w = ParticleNumber(s), WindingNumber(s; wmax)
    sample!(s, moves, (n, w); thermalisation = 100_000, steps = 200_000, every = 1)
    @test luttinger_parameter(n, w).error > 0
    measure!(s, moves, (w,); steps = 50_000, every = 1)   # w has seen more samples than n
    @test_throws ArgumentError luttinger_parameter(n, w)
end
