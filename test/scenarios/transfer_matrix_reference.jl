# The transfer-matrix reference of test/helpers/transfer_matrix.jl, checked without sampling:
# against the closed forms it must reproduce, for convergence in the grid, and in the
# classical limit.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "transfer_matrix.jl"))

@testset "Transfer matrix reproduces the harmonic ring polymer" begin
    β, M = 1.0, 10
    r = transfer_matrix(x -> 0.5 * x[1]^2, 16.0, 0.5, β / M, M; n = 80, dim = 1)
    @test r.energy ≈ exact_energy_1(β, M, 1) atol = 1.0e-10
    @test sum(r.density .* r.axis .^ 2) * step(r.axis) ≈ mode_x2(periodic(M), β / M, 1.0, M, 1.0) atol = 1.0e-10
    @test sum(r.density) * step(r.axis) ≈ 1

    r = transfer_matrix(x -> 0.5 * (x[1]^2 + x[2]^2), 10.0, 0.5, β / M, M; n = 36, dim = 2)
    @test r.energy ≈ exact_energy_1(β, M, 2) atol = 1.0e-4
    @test sum(r.density .* (r.axis .^ 2 .+ transpose(r.axis) .^ 2)) * step(r.axis)^2 ≈
        2 * mode_x2(periodic(M), β / M, 1.0, M, 1.0) atol = 1.0e-4
end

# The link of the reference is the propagator on the torus, images included, so the free
# particle has the energy of the momentum sum for any M. With four beads on a ring of two
# thermal lengths a link reaches half the ring with probability erfc(L/(4√(λτ))) = 0.05; a
# link that kept only its nearest image would give a different energy there.
@testset "Transfer matrix reproduces the free particle on a ring" begin
    β, L, λ = 1.0, 2.0, 0.5
    exact, _ = free_bosons(β, L, λ, 1, 1)
    for M in (4, 16, 64)
        r = transfer_matrix(x -> 0.0, L, λ, β / M, M; n = 64, dim = 1)
        @test r.energy ≈ exact atol = 1.0e-9
        @test all(≈(1 / L), r.density)
    end
end

# The grids of test/scenarios/optical_lattice_one_particle.jl against finer ones: the square
# lattice (24² against 32²) and the ring lattice of field norm 25 (40² against 50²), whose
# unit cell fills the box and has finer structure.
@testset "Transfer matrix converges in the grid: $name" for (name, n, L, coarse_grid, fine_grid, nbins, tolerance) in (
        ("square lattice", 1, 2.0, 24, 32, 8, 1.0e-5),
        ("ring lattice", 25, 5.0, 40, 50, 10, 1.0e-4),
    )
    V = OpticalLattice(-6.0, lattice_angles(n))
    β, M, λ = 1.0, 8, 1 / π^2
    coarse = transfer_matrix(x -> PathIntegralMonteCarlo.potential(V, x), L, λ, β / M, M; n = coarse_grid, dim = 2)
    fine = transfer_matrix(x -> PathIntegralMonteCarlo.potential(V, x), L, λ, β / M, M; n = fine_grid, dim = 2)
    @test coarse.energy ≈ fine.energy atol = tolerance
    @test bin_average(coarse.density, nbins) ≈ bin_average(fine.density, nbins) atol = 1.0e-5
end

@testset "Bin averages integrate the interpolant exactly" begin
    n, nbins = 24, 8
    x = grid_axis(1.0, n)
    edges = range(-0.5, 0.5; length = nbins + 1)
    # ∫ (1 + cos 2πq x) dx over a bin, divided by its width
    for q in (1, 3)
        exact = [1 + (sinpi(2q * edges[b + 1]) - sinpi(2q * edges[b])) / (2π * q * step(edges)) for b in 1:nbins]
        @test bin_average(1 .+ cospi.(2q .* x), nbins) ≈ exact
        @test bin_average((1 .+ cospi.(2q .* x)) * transpose(1 .+ cospi.(2 .* x)), nbins) ≈
            exact * transpose(bin_average(1 .+ cospi.(2 .* x), nbins))
    end
end

# A heavy particle is classical: as λ → 0 the ring polymer shrinks to a point with the
# Boltzmann weight exp(-βV), and the energy is d/2β + ⟨V⟩. The first quantum correction is
# linear in λ, so halving λ halves the distance to the classical value.
@testset "Transfer matrix reaches the classical limit" begin
    β, M, L, V₀ = 1.0, 4, 1.0, 3.0
    V(x) = -V₀ * cospi(x[1])^2
    x = grid_axis(L, 400)
    w = exp.(-β .* V.(tuple.(x)))
    classical = 1 / 2β + sum(V.(tuple.(x)) .* w) / sum(w)
    deviation(λ) = transfer_matrix(V, L, λ, β / M, M; n = 400, dim = 1).energy - classical
    @test abs(deviation(2.0e-4)) < 1.0e-2
    @test deviation(4.0e-4) / deviation(2.0e-4) ≈ 2 rtol = 0.02
    r = transfer_matrix(V, L, 1.0e-4, β / M, M; n = 400, dim = 1)
    @test r.density ≈ w ./ (sum(w) * step(x)) rtol = 0.01
end
