using PathIntegralMonteCarlo, Test
import PathIntegralMonteCarlo: pair_action, pair_action_derivative, interaction_range, is_exact_propagator, core_radius

include(joinpath(@__DIR__, "..", "helpers", "references.jl"))

struct UnprunedWrapper{I <: PathIntegralMonteCarlo.AbstractInteraction} <: PathIntegralMonteCarlo.AbstractInteraction
    U::I
end
pair_action(w::UnprunedWrapper, rr, rr′, dd, τ, λ) = pair_action(w.U, rr, rr′, dd, τ, λ)
pair_action_derivative(w::UnprunedWrapper, rr, rr′, dd, τ, λ) = pair_action_derivative(w.U, rr, rr′, dd, τ, λ)
is_exact_propagator(w::UnprunedWrapper) = is_exact_propagator(w.U)
core_radius(w::UnprunedWrapper) = core_radius(w.U)

@testset "PairCorrelation validation and basic API" begin
    s1 = System(NoPotential(); N = 1, M = 4, β = 1.0, L = 10.0, dim = 2, seed = 1)
    s2 = System(NoPotential(); N = 4, M = 4, β = 1.0, L = 10.0, dim = 2, seed = 2)
    s3 = System(NoPotential(); N = 4, M = 4, β = 1.0, L = 12.0, dim = 2, seed = 3)

    @test_throws ArgumentError PairCorrelation(s1)
    @test_throws ArgumentError PairCorrelation(s2; nbins = 0)
    @test_throws ArgumentError PairCorrelation(s2; rmax = 0.0)
    @test_throws ArgumentError PairCorrelation(s2; rmax = -1.0)
    @test_throws ArgumentError PairCorrelation(s2; rmax = 5.1)

    g = PairCorrelation(s2; nbins = 10, rmax = 4.0)
    @test sample_count(g) == 0
    @test_throws ArgumentError measure!(s3, (Displace(0.5),), (g,); steps = 10, every = 5)
    @test_throws ArgumentError distribution(g)

    measure!(s2, (Displace(0.5),), (g,); steps = 40, every = 5)
    @test sample_count(g) == 8
    d = distribution(g)
    @test length(d.axis) == 10
    @test length(d.mean) == 10
    @test length(d.error) == 10
    @test all(isfinite, d.mean)
    cov = covariance(g; points = [1, 2])
    @test size(cov) == (2, 2)
end

@testset "PairCorrelation CellList O(N) is bit-identical to O(N^2) in 1D, 2D, and 3D" begin
    cases = (
        (1, 32, 10, 1.0, 40.0, 4.0, PathIntegralMonteCarlo.prepare_interaction(PairPotentialInteraction(HardCorePotential(0.15); rmax = 0.8, ngrid = 24), 1, 0.1, 0.5)),
        (2, 64, 10, 1.0, 32.0, 3.5, PathIntegralMonteCarlo.prepare_interaction(ContactInteraction(2.0; rmax = 1.0, ngrid = 24), 2, 0.1, 0.5)),
        (3, 128, 8, 0.5, 24.0, 2.5, PathIntegralMonteCarlo.prepare_interaction(PairPotentialInteraction(HardCorePotential(0.2); rmax = 0.8, ngrid = 24), 3, 0.5 / 8, 0.5)),
    )
    for (dim, N, M, β, L, rmax, U) in cases
        s_cell = System(NoPotential(), U; N, M, β, L, dim, λ = 0.5, seed = 910 + dim, cache_pairs = false)
        s_brute = System(NoPotential(), UnprunedWrapper(U); N, M, β, L, dim, λ = 0.5, seed = 910 + dim, cache_pairs = false)
        g_cell = PairCorrelation(s_cell; nbins = 25, rmax)
        g_brute = PairCorrelation(s_brute; nbins = 25, rmax)
        for _ in 1:3
            PathIntegralMonteCarlo.observe!(g_cell, s_cell)
            PathIntegralMonteCarlo.observe!(g_brute, s_brute)
        end
        d_cell = distribution(g_cell)
        d_brute = distribution(g_brute)
        @test d_cell.axis == d_brute.axis
        @test d_cell.mean === d_brute.mean || all(d_cell.mean .=== d_brute.mean)
        @test all(d_cell.error .=== d_brute.error)
    end
end

@testset "PairCorrelation g(r) = 1 for uniform uncorrelated gas in 1D, 2D, and 3D" begin
    # Free distinguishable particles (no Permute) in a periodic box have uniform uncorrelated
    # pair distances, so g(r) = 1 identically in every bin r < L / 2.
    for (dim, N, L, rmax) in ((1, 20, 20.0, 6.0), (2, 24, 14.0, 5.0), (3, 24, 10.0, 4.0))
        s = System(NoPotential(); N, M = 4, β = 0.2, L, dim, λ = 0.5, seed = 920 + dim)
        moves = (Displace(L / 4), Reshape(2))
        thermalise!(s, moves; steps = 4_000)
        g = PairCorrelation(s; nbins = 8, rmax)
        measure!(s, moves, (g,); steps = 60_000, every = 60)
        d = distribution(g)
        # Skip the innermost bin where very small shell volume in 3D can have few counts.
        for i in 2:length(d.mean)
            @test abs(d.mean[i] - 1.0) <= 3.5 * d.error[i]
        end
    end
end

@testset "PairCorrelation zero allocations under CellList" begin
    U = PathIntegralMonteCarlo.prepare_interaction(ContactInteraction(1.5; rmax = 1.0, ngrid = 24), 2, 0.1, 0.5)
    s = System(NoPotential(), U; N = 64, M = 10, β = 1.0, L = 32.0, dim = 2, λ = 0.5, seed = 930, cache_pairs = false)
    g = PairCorrelation(s; nbins = 40, rmax = 3.0)
    PathIntegralMonteCarlo.observe!(g, s)
    @test (@allocated PathIntegralMonteCarlo.observe!(g, s)) == 0
end

@testset "Adaptive Reshape staging length tuning, freeze, and exact detailed balance" begin
    @test_throws ArgumentError Reshape(4; target = (0.0, 0.5))
    @test_throws ArgumentError Reshape(4; target = (0.6, 0.4))
    @test_throws ArgumentError Reshape(4; target = (0.5, 1.0))
    @test_throws ArgumentError Reshape(4; scale = 0.9)
    @test_throws ArgumentError Reshape(4; scale = Inf)

    # Large-M stiff trapped system: geometric scaling converges rapidly from both too-small (2)
    # and too-large (120) initial staging lengths into an interior optimum for [0.3, 0.5],
    # and freezes strictly during measure!.
    M = 128
    s_lo = System(HarmonicTrap(16.0); N = 4, M, β = 8.0, L = 24.0, dim = 2, λ = 0.5, seed = 940)
    r_lo = Reshape(2; target = (0.3, 0.5), scale = 1.25)
    thermalise!(s_lo, (r_lo,); steps = 6_000)
    m_lo = move_size(r_lo)
    @test 10 < m_lo < 100

    s_hi = System(HarmonicTrap(16.0); N = 4, M, β = 8.0, L = 24.0, dim = 2, λ = 0.5, seed = 941)
    r_hi = Reshape(120; target = (0.3, 0.5), scale = 1.25)
    thermalise!(s_hi, (r_hi,); steps = 6_000)
    m_hi = move_size(r_hi)
    @test 10 < m_hi < 100
    # Both initialisations converge to a comparable staging length.
    @test 0.5 * m_hi <= m_lo <= 2.0 * m_hi

    # Frozen during measure! with zero allocations.
    e = ThermodynamicEnergy(s_lo)
    measure!(s_lo, (r_lo,), (e,); steps = 200, every = 10)
    @test move_size(r_lo) == m_lo
    @test (@allocated measure!(s_lo, (r_lo,), (e,); steps = 200, every = 10)) == 0
    @test move_size(r_lo) == m_lo

    # Exact finite-M stationarity with adaptive Reshape dominating the chain.
    s_stat = System(HarmonicTrap(1.0); N = 2, M = 32, β = 2.0, L = 20.0, dim = 2, λ = 0.5, seed = 942)
    moves = (Displace(0.5; weight = 1.0), Reshape(2; weight = 10.0, target = (0.3, 0.5), scale = 1.25))
    thermalise!(s_stat, moves; steps = 20_000)
    frozen_m = move_size(moves[2])
    energy = ThermodynamicEnergy(s_stat)
    measure!(s_stat, moves, (energy,); steps = 150_000, every = 10)
    @test move_size(moves[2]) == frozen_m
    E_exact, _ = trapped_bosons(2.0, 32, 2, 1) # distinguishable (no Permute): 2 * single-particle E
    E_est = estimate(energy)
    @test abs(E_est.mean - 2 * E_exact) <= 3.5 * E_est.error
end
