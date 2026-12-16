# Windowed centroid virial energy estimator (`CentroidVirialEnergy(s; window = W)`,
# docs/derivations.md §9.1, ADR 0117): boundary checks, W = 1 reduction to
# ThermodynamicEnergy, exact finite-M unbiasedness at W = 1, intermediate W, and W = M
# across Primitive, TakahashiImada (coupled forces), periodic winding, GrandCanonical,
# ContactInteraction, Replicas, and KernelEx(CPU()).
using PIMC, KernelAbstractions, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "calibration.jl"))

@testset "Boundary checks for window" begin
    s = System(HarmonicTrap(1.0); N = 2, M = 8, β = 1.0, L = 16.0, seed = 1)
    @test_throws ArgumentError CentroidVirialEnergy(s; window = -1)
    @test_throws ArgumentError CentroidVirialEnergy(s; window = 9)
    e = CentroidVirialEnergy(s; window = 4)
    @test sample_count(e) == 0
    s_small = System(HarmonicTrap(1.0); N = 2, M = 4, β = 1.0, L = 16.0, seed = 1)
    @test_throws ArgumentError measure!(s_small, canonical_moves(s_small), (e,); steps = 10)
end

@testset "window = 1 matches ThermodynamicEnergy when single-link images are negligible" begin
    for (label, s) in (
            ("Primitive trap+pair", System(HarmonicTrap(1.0), HarmonicInteraction(1.5); N = 3, M = 12, β = 2.0, L = 20.0, dim = 2, λ = 0.5, seed = 11)),
            ("TI coupled pair", System(HarmonicTrap(1.0), HarmonicInteraction(1.5); N = 3, M = 8, β = 2.0, L = 20.0, dim = 2, λ = 0.5, action = TakahashiImada(), seed = 12)),
            ("Contact 2D", System(NoPotential(), ContactInteraction(2.0; rmax = 3.5); N = 4, M = 12, β = 1.0, L = 8.0, dim = 2, λ = 0.5, seed = 13)),
            ("Free 3D winding", System(NoPotential(); N = 4, M = 12, β = 2.0, L = 6.0, dim = 3, λ = 0.5, seed = 14)),
        )
        moves = worm_moves(s)
        thermalise!(s, moves; steps = 5_000)
        Et = ThermodynamicEnergy(s)
        E1 = CentroidVirialEnergy(s; window = 1)
        measure!(s, moves, (Et, E1); steps = 20_000, every = 10)
        @test estimate(Et).mean ≈ estimate(E1).mean rtol = 1.0e-10
        @test estimate(Et).error ≈ estimate(E1).error rtol = 1.0e-10
    end
end

@testset "Primitive interacting bosons in a trap: W = 1, 4, M = 12" begin
    s = System(HarmonicTrap(1.0), HarmonicInteraction(1.5); N = 3, M = 12, β = 2.0, L = 20.0, dim = 2, λ = 0.5, seed = 21)
    moves = worm_moves(s)
    thermalise!(s, moves; steps = 40_000)
    obs = (CentroidVirialEnergy(s; window = 1), CentroidVirialEnergy(s; window = 4), CentroidVirialEnergy(s; window = 12))
    measure!(s, moves, obs; steps = 400_000, every = 10)
    exact, _, _ = pair_bosons(2.0, 12, 2, 3; κ = 1.5)
    for o in obs
        @test agrees(estimate(o), exact)
    end
end

@testset "Takahashi-Imada coupled pair forces: W = 1, 3, M = 8" begin
    s = System(HarmonicTrap(1.0), HarmonicInteraction(1.5); N = 3, M = 8, β = 2.0, L = 20.0, dim = 2, λ = 0.5, action = TakahashiImada(), seed = 22)
    moves = worm_moves(s)
    thermalise!(s, moves; steps = 40_000)
    obs = (CentroidVirialEnergy(s; window = 1), CentroidVirialEnergy(s; window = 3), CentroidVirialEnergy(s; window = 8))
    measure!(s, moves, obs; steps = 400_000, every = 10)
    exact = ti_pair_bosons(2.0, 8, 2, 3; κ = 1.5)[1]
    for o in obs
        @test agrees(estimate(o), exact)
    end
end

@testset "Periodic 3D free bosons with winding: W = 1, 4, M = 12" begin
    s = System(NoPotential(); N = 4, M = 12, β = 2.0, L = 6.0, dim = 3, λ = 0.5, seed = 23)
    moves = worm_moves(s)
    thermalise!(s, moves; steps = 40_000)
    obs = (CentroidVirialEnergy(s; window = 1), CentroidVirialEnergy(s; window = 4), CentroidVirialEnergy(s; window = 12))
    measure!(s, moves, obs; steps = 400_000, every = 10)
    exact = free_bosons(2.0, 6.0, 0.5, 3, 4)[1]
    for o in obs
        @test agrees(estimate(o), exact)
    end
end

@testset "Grand-canonical trap bosons: W = 1, 4, M = 8" begin
    β, M, dim, μ, cap = 1.5, 8, 2, 0.5, 14
    s = System(HarmonicTrap(1.0); N = 2, M, β, L = 16.0, dim, λ = 0.5, ensemble = GrandCanonical(μ; capacity = cap), seed = 24)
    moves = worm_moves(s)
    thermalise!(s, moves; steps = 40_000)
    obs = (CentroidVirialEnergy(s; window = 1), CentroidVirialEnergy(s; window = 4), CentroidVirialEnergy(s; window = 8))
    measure!(s, moves, obs; steps = 400_000, every = 10)
    τ = β / M
    z(k) = exp(dim * mode_lnz(periodic(k * M), τ, 1.0))
    ε(k) = dim * k * mode_energy(periodic(k * M), τ, 1.0, k * M)
    Z, E_canon = ideal_boson_ladder(z, ε, cap)
    exact = grand_canonical_moments(Z, E_canon, β, μ; V = 16.0^dim).energy
    for o in obs
        @test agrees(estimate(o), exact)
    end
end

@testset "2D ContactInteraction exact pair propagator: W = 1, 4, M = 12" begin
    s = System(NoPotential(), ContactInteraction(2.0; rmax = 3.5); N = 4, M = 12, β = 1.0, L = 8.0, dim = 2, λ = 0.5, seed = 25)
    moves = worm_moves(s)
    thermalise!(s, moves; steps = 40_000)
    Et = ThermodynamicEnergy(s)
    obs = (CentroidVirialEnergy(s; window = 4), CentroidVirialEnergy(s; window = 12))
    measure!(s, moves, (Et, obs...); steps = 300_000, every = 10)
    et = estimate(Et)
    for o in obs
        e = estimate(o)
        @test abs(e.mean - et.mean) < 4 * hypot(e.error, et.error)
    end
end

@testset "Replicas and KernelEx(CPU()) match HostLoop" begin
    s1 = System(HarmonicTrap(1.0), HarmonicInteraction(1.5); N = 3, M = 8, β = 1.5, L = 16.0, dim = 2, λ = 0.5, seed = 31)
    r1 = Replicas(s1, canonical_moves(s1); count = 4)
    o1 = (CentroidVirialEnergy(s1; window = 3),)
    thermalise!(r1; steps = 2_000, executor = KernelEx(PIMC.HostLoop()))
    measure!(r1, o1; steps = 10_000, every = 10, executor = KernelEx(PIMC.HostLoop()))

    s2 = System(HarmonicTrap(1.0), HarmonicInteraction(1.5); N = 3, M = 8, β = 1.5, L = 16.0, dim = 2, λ = 0.5, seed = 31)
    r2 = Replicas(s2, canonical_moves(s2); count = 4)
    o2 = (CentroidVirialEnergy(s2; window = 3),)
    thermalise!(r2; steps = 2_000, executor = KernelEx(KernelAbstractions.CPU()))
    measure!(r2, o2; steps = 10_000, every = 10, executor = KernelEx(KernelAbstractions.CPU()))

    @test estimate(o1[1]).mean ≈ estimate(o2[1]).mean rtol = 1.0e-12
    @test estimate(o1[1]).error ≈ estimate(o2[1]).error rtol = 1.0e-12
end
