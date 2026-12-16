# Deterministic checks of the exact G-sector references of test/helpers/worm_references.jl
# (docs/derivations.md §12.5, §12.6): the transfer matrix on a ring against the Gaussian
# chains of the unbounded trap and against the closed forms of free particles, its grid
# convergence on the rings of the tests, and the head-to-tail reference against its limits.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "worm_references.jl"))

@testset "The transfer matrix on a wide ring reproduces the Gaussian chains of the trap" begin
    # a ring far wider than the cloud is the unbounded trap
    τ, links, L = 0.5, 6, 14.0
    closed, open, cosine = ring_trap_chains(τ, L, links; n = 140)
    @test closed[links] ≈ exp(mode_lnz(periodic(links), τ, 1.0)) rtol = 1.0e-9
    @test all(open[ℓ] ≈ open_chain_weight(ℓ, τ, 1.0) for ℓ in 1:links)
    @test all(cosine[ℓ, q] ≈ exp(-(2π * q / L)^2 * open_chain_end_variance(ℓ, τ, 1.0) / 2) for ℓ in 1:links, q in 1:2)
end

@testset "The end variance of the Gaussian chain" begin
    # without a trap x₀ - x_ℓ has variance 2λℓτ = ℓτ (a weak trap fixes the centre), less with it
    @test open_chain_end_variance(1, 0.3, 1.0e-4) ≈ 0.3 rtol = 1.0e-6
    @test open_chain_end_variance(7, 0.3, 1.0e-4) ≈ 7 * 0.3 rtol = 1.0e-6
    @test open_chain_end_variance(7, 0.3, 1.0) < 7 * 0.3
end

@testset "The transfer matrix without a potential reproduces the free torus" begin
    τ, L, λ, links = 0.25, 2.5, 0.5, 8
    closed, open, cosine = coordinate_chains(x -> 0.0, τ, L, λ, links; n = 120)
    @test all(closed[ℓ] ≈ free_cycle(ℓ, τ, L, λ).z for ℓ in 1:links)
    @test all(open[ℓ] ≈ L for ℓ in 1:links)
    @test all(isapprox(cosine[ℓ, q], free_cosine(ℓ, q, τ, L, λ); atol = 1.0e-9) for ℓ in 1:links, q in 1:2)
end

@testset "The ring references are converged on the grid" begin
    # the trap has a kink at the edge of the cell, and the references converge as the square
    # of the grid spacing: relative 3e-5 for the weights and absolute 1e-6 for the moments at
    # the 240 points used
    coarse = ring_trap_chains(0.5, 3.0, 18; n = 120)
    fine = ring_trap_chains(0.5, 3.0, 18; n = 240)
    @test all(isapprox.(coarse[1], fine[1]; rtol = 2.0e-4))
    @test all(isapprox.(coarse[2], fine[2]; rtol = 2.0e-4))
    @test all(isapprox.(coarse[3], fine[3]; atol = 1.0e-5))
end

@testset "The head-to-tail reference" begin
    β, M, d = 3.0, 6, 2
    τ = β / M
    # one particle in a wide ring: the gap distribution follows the open-chain weights and
    # the moments are those of the Gaussian chain of M - g links
    L = 14.0
    P, c = ring_trap_head_tail(β, M, L, d, 1; mbar = M - 1, n = 140)
    weights = [open_chain_weight(M - g, τ, 1.0)^d for g in 1:(M - 1)]
    @test P ≈ weights ./ sum(weights)
    @test all(c[g, q] ≈ exp(-(2π * q / L)^2 * open_chain_end_variance(M - g, τ, 1.0) / 2) for g in 1:(M - 1), q in 1:2)
    # bosons on the ring of the tests: a distribution over the gaps, moments within [-1, 1]
    for N in 1:3
        P, c = ring_trap_head_tail(β, M, 3.0, d, N; mbar = M - 1)
        @test sum(P) ≈ 1
        @test all(>(0), P)
        @test all(x -> abs(x) <= 1, c)
    end
    # free bosons: every open chain weighs L^d, so the gaps are uniform for one particle, and
    # the head cycles of k particles mix the moments e^{-λ(kM - g)τ(2πq/L)²}
    β, M, L, λ = 1.0, 4, 2.5, 0.5
    P, c = free_head_tail(β, M, L, λ, d, 1; mbar = M - 1)
    @test P ≈ fill(1 / (M - 1), M - 1)
    @test all(c[g, q] ≈ free_cosine(M - g, q, β / M, L, λ) for g in 1:(M - 1), q in 1:2)
    P, c = free_head_tail(β, M, L, λ, d, 3; mbar = M - 1)
    @test P ≈ fill(1 / (M - 1), M - 1)
    @test all(free_cosine(3M - g, q, β / M, L, λ) < c[g, q] < free_cosine(M - g, q, β / M, L, λ) for g in 1:(M - 1), q in 1:2)
end

@testset "The G-sector probability sums the head-to-tail weights" begin
    # the free torus in closed form and on the grid give one sector probability
    β, M, L, λ, d, N = 1.0, 4, 2.5, 0.5, 2, 3
    τ = β / M
    closed, open, _ = coordinate_chains(x -> 0.0, τ, L, λ, N * M; n = 120)
    kw = (; sector_weight = 0.3, mbar = M - 1)
    grid = sector_probability(k -> closed[k * M]^d, ℓ -> open[ℓ]^d, N; λ, τ, d, M, kw...)
    @test grid ≈ free_sector_probability(β, M, L, λ, d, N; kw...)
end
