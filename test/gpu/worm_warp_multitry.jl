# Unified GPU Worm + CellList + Workgroup-per-Chain + Warp-Parallel Multi-Try Metropolis:
# verifies exact numerical agreement (HostLoop vs 1t vs W-lane) across GrandCanonical worm
# workloads (harmonic trap, contact + CellList, 3D Aziz He-4), exact finite-M energy/N/CF pulls,
# MultiTryDisplace stationarity against exact finite-M results, and state_io round-trip.
using PathIntegralMonteCarlo, Test, Adapt, KernelAbstractions
using PathIntegralMonteCarlo: ChainLast, HostLoop, check_invariants
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))

@testset "Workgroup-per-chain worm + GrandCanonical: HostLoop vs 1t vs W-lane" begin
    host_ex = KernelEx(HostLoop(); layout = ChainLast())
    ka1_ex = KernelEx(KernelAbstractions.CPU(); layout = ChainLast(), lanes_per_chain = 1)
    ka4_ex = KernelEx(KernelAbstractions.CPU(); layout = ChainLast(), lanes_per_chain = 4)
    ka8_ex = KernelEx(KernelAbstractions.CPU(); layout = ChainLast(), lanes_per_chain = 8)

    # 1. GrandCanonical harmonic trap + HarmonicInteraction (both cache_pairs = false and true)
    for (cache_pairs, kaW_ex) in ((false, ka4_ex), (false, ka8_ex), (true, ka4_ex))
        s_h = System(HarmonicTrap(1.0), HarmonicInteraction(0.5); N = 3, M = 8, β = 1.0, L = 12.0, dim = 2, ensemble = GrandCanonical(1.5; capacity = 8), seed = 101, initial_extent = 1.5, cache_pairs)
        s_1 = System(HarmonicTrap(1.0), HarmonicInteraction(0.5); N = 3, M = 8, β = 1.0, L = 12.0, dim = 2, ensemble = GrandCanonical(1.5; capacity = 8), seed = 101, initial_extent = 1.5, cache_pairs)
        s_w = System(HarmonicTrap(1.0), HarmonicInteraction(0.5); N = 3, M = 8, β = 1.0, L = 12.0, dim = 2, ensemble = GrandCanonical(1.5; capacity = 8), seed = 101, initial_extent = 1.5, cache_pairs)
        r_h = Replicas(s_h, worm_moves(s_h); count = 4, executor = host_ex)
        r_1 = Replicas(s_1, worm_moves(s_1); count = 4, executor = ka1_ex)
        r_w = Replicas(s_w, worm_moves(s_w); count = 4, executor = kaW_ex)
        thermalise!(r_h; steps = 2_000, executor = host_ex)
        thermalise!(r_1; steps = 2_000, executor = ka1_ex)
        thermalise!(r_w; steps = 2_000, executor = kaW_ex)
        o_h = (ThermodynamicEnergy(s_h), ParticleNumber(s_h))
        o_1 = (ThermodynamicEnergy(s_1), ParticleNumber(s_1))
        o_w = (ThermodynamicEnergy(s_w), ParticleNumber(s_w))
        measure!(r_h, o_h; steps = 1_000, every = 10, executor = host_ex)
        measure!(r_1, o_1; steps = 1_000, every = 10, executor = ka1_ex)
        measure!(r_w, o_w; steps = 1_000, every = 10, executor = kaW_ex)
        @test isapprox(estimate(o_h[1]).mean, estimate(o_w[1]).mean; rtol = 1.0e-12)
        @test isapprox(estimate(o_1[1]).mean, estimate(o_w[1]).mean; rtol = 1.0e-12)
        @test isapprox(estimate(o_h[2]).mean, estimate(o_w[2]).mean; rtol = 1.0e-12)
        @test check_invariants(r_w)
    end

    # 2. GrandCanonical ContactInteraction + active CellList + cache_pairs = false
    s_h = System(NoPotential(), ContactInteraction(0.5; rmax = 1.2, ngrid = 16); N = 12, M = 8, β = 1.0, L = 12.0, dim = 2, ensemble = GrandCanonical(0.5; capacity = 24), seed = 102, cache_pairs = false)
    s_w = System(NoPotential(), ContactInteraction(0.5; rmax = 1.2, ngrid = 16); N = 12, M = 8, β = 1.0, L = 12.0, dim = 2, ensemble = GrandCanonical(0.5; capacity = 24), seed = 102, cache_pairs = false)
    m_h, m_w = worm_moves(s_h), worm_moves(s_w)
    r_h = Replicas(s_h, m_h; count = 4, executor = host_ex)
    r_w = Replicas(s_w, m_w; count = 4, executor = ka4_ex)
    thermalise!(r_h; steps = 2_000, executor = host_ex)
    thermalise!(r_w; steps = 2_000, executor = ka4_ex)
    o_h = (ThermodynamicEnergy(s_h), ParticleNumber(s_h), CondensateFraction(s_h, m_h))
    o_w = (ThermodynamicEnergy(s_w), ParticleNumber(s_w), CondensateFraction(s_w, m_w))
    measure!(r_h, o_h; steps = 1_000, every = 10, executor = host_ex)
    measure!(r_w, o_w; steps = 1_000, every = 10, executor = ka4_ex)
    @test isapprox(estimate(o_h[1]).mean, estimate(o_w[1]).mean; rtol = 1.0e-12)
    @test isapprox(estimate(o_h[2]).mean, estimate(o_w[2]).mean; rtol = 1.0e-12)
    @test isapprox(estimate(o_h[3]).mean, estimate(o_w[3]).mean; rtol = 1.0e-12)
    @test check_invariants(r_w)

    # 3. 3D Aziz He-4 with worm moves + CellList + cache_pairs = false
    U_he = PrimitivePairInteraction(AzizPotential(); rmax = 4.0)
    s_he_h = System(NoPotential(), U_he; N = 8, M = 8, β = 0.5, L = 9.0, dim = 3, λ = 6.0596, seed = 103, cache_pairs = false)
    s_he_w = System(NoPotential(), U_he; N = 8, M = 8, β = 0.5, L = 9.0, dim = 3, λ = 6.0596, seed = 103, cache_pairs = false)
    m_he_h = (Displace(0.4), Reshape(3), OpenClose(4; sector_weight = 3.0), AdvanceRecede(2), Swap(3))
    m_he_w = (Displace(0.4), Reshape(3), OpenClose(4; sector_weight = 3.0), AdvanceRecede(2), Swap(3))
    r_he_h = Replicas(s_he_h, m_he_h; count = 4, executor = host_ex)
    r_he_w = Replicas(s_he_w, m_he_w; count = 4, executor = ka4_ex)
    thermalise!(r_he_h; steps = 3_000, executor = host_ex)
    thermalise!(r_he_w; steps = 3_000, executor = ka4_ex)
    o_he_h = (ThermodynamicEnergy(s_he_h),)
    o_he_w = (ThermodynamicEnergy(s_he_w),)
    measure!(r_he_h, o_he_h; steps = 500, every = 10, executor = host_ex)
    measure!(r_he_w, o_he_w; steps = 500, every = 10, executor = ka4_ex)
    @test isapprox(estimate(o_he_h[1]).mean, estimate(o_he_w[1]).mean; rtol = 1.0e-12)
    @test check_invariants(r_he_w)
end

@testset "Workgroup-per-chain worm: exact finite-M energy, N, and CondensateFraction" begin
    ex = KernelEx(KernelAbstractions.CPU(); layout = ChainLast(), lanes_per_chain = 4)

    # GrandCanonical 1D harmonic trap: exact finite-M energy and particle number
    β, M, L, d, μ, cap = 1.0, 8, 12.0, 1, 0.8, 5
    s = System(HarmonicTrap(1.0); N = 2, M, β, L, dim = d, ensemble = GrandCanonical(μ; capacity = cap), seed = 104, cache_pairs = false)
    moves = worm_moves(s)
    r = Replicas(s, moves; count = 16, executor = ex)
    thermalise!(r; steps = 10_000, executor = ex)
    obs = (energy = ThermodynamicEnergy(s), n = ParticleNumber(s))
    measure!(r, obs; steps = 20_000, every = 10, executor = ex)
    τ = β / M
    Z, E_ladder = ideal_boson_ladder(
        k -> exp(d * mode_lnz(periodic(k * M), τ, 1.0)),
        k -> d * k * mode_energy(periodic(k * M), τ, 1.0, k * M),
        cap,
    )
    exact = grand_canonical_moments(Z, E_ladder, β, μ; V = L^d)
    @test agrees(estimate(obs.energy), exact.energy)
    @test agrees(estimate(obs.n), exact.N)
    @test check_invariants(r)

    # Canonical 2 ideal bosons on a torus: exact energy and CondensateFraction
    β2, M2, L2, λ2, d2, N2 = 2.0, 8, 4.0, 0.5, 2, 2
    s2 = System(NoPotential(); N = N2, M = M2, β = β2, L = L2, λ = λ2, dim = d2, seed = 105, cache_pairs = false)
    moves2 = worm_moves(s2)
    r2 = Replicas(s2, moves2; count = 16, executor = ex)
    thermalise!(r2; steps = 10_000, executor = ex)
    obs2 = (energy = ThermodynamicEnergy(s2), cf = CondensateFraction(s2, moves2))
    measure!(r2, obs2; steps = 20_000, every = 10, executor = ex)
    exact_E, _ = free_bosons(β2, L2, λ2, d2, N2)
    Zc = canonical_partition_functions(k -> free_cycle(k, β2, L2, λ2).z^d2, N2)
    exact_cf = sum(Zc[N2 - k + 1] for k in 1:N2) / (N2 * Zc[N2 + 1])
    @test agrees(estimate(obs2.energy), exact_E)
    @test agrees(estimate(obs2.cf), exact_cf)
    @test check_invariants(r2)
end

@testset "MultiTryDisplace: construction, state_io, and exact detailed balance" begin
    @test_throws ArgumentError MultiTryDisplace(0.0)
    @test_throws ArgumentError MultiTryDisplace(-1.0)
    @test_throws ArgumentError MultiTryDisplace(1.0; trials = 0)
    @test_throws ArgumentError MultiTryDisplace(1.0; trials = -2)
    m = MultiTryDisplace(0.5; trials = 8, weight = 2.0)
    @test move_size(m) == 0.5

    # Stationarity with MultiTryDisplace dominating the chain (weight = 9) on 2 interacting bosons
    β, M, d, κ = 1.0, 10, 2, 2.0
    s = System(HarmonicTrap(1.0), HarmonicInteraction(κ); N = 2, M, β, L = 16.0, dim = d, seed = 106, initial_extent = 2.0)
    moves = (MultiTryDisplace(1.0; trials = 8, weight = 9), Reshape(5), Permute(5))
    ex = KernelEx(KernelAbstractions.CPU(); layout = ChainLast(), lanes_per_chain = 4)
    r = Replicas(s, moves; count = 16, executor = ex)
    thermalise!(r; steps = 2_000, executor = ex)
    obs = (ThermodynamicEnergy(s), VirialEnergy(s))
    measure!(r, obs; steps = 6_000, every = 10, executor = ex)
    exact = exact_energy_2(β, M, d; κ, bosons = true)
    e = estimate(obs[1])
    ev = estimate(obs[2])
    @test abs(e.mean - exact) < 4 * max(e.error, replica_error(obs[1]))
    @test abs(ev.mean - exact) < 4 * max(ev.error, replica_error(obs[2]))
    @test check_invariants(r)

    # state_io round-trip
    s_io = System(HarmonicTrap(1.0); N = 2, M = 6, β = 1.0, L = 12.0, seed = 107)
    moves_io = (MultiTryDisplace(0.8; trials = 4), Reshape(3))
    obs_io = (ThermodynamicEnergy(s_io),)
    thermalise!(s_io, moves_io; steps = 50)
    measure!(s_io, moves_io, obs_io; steps = 50, every = 10)
    buf = IOBuffer()
    write_state(buf, s_io, moves_io, obs_io)
    seekstart(buf)
    s_io2 = System(HarmonicTrap(1.0); N = 2, M = 6, β = 1.0, L = 12.0, seed = 999)
    moves_io2 = (MultiTryDisplace(0.1; trials = 4), Reshape(3))
    obs_io2 = (ThermodynamicEnergy(s_io2),)
    read_state!(buf, s_io2, moves_io2, obs_io2)
    @test move_size(moves_io2[1]) == move_size(moves_io[1])
    @test attempts(moves_io2[1]) == attempts(moves_io[1])
    @test positions(s_io2) == positions(s_io)
end

@testset "MultiTryDisplace: HostLoop vs 1t vs W-lane agreement (dense, CellList, HardCore, TI)" begin
    host_ex = KernelEx(HostLoop(); layout = ChainLast())
    ka1_ex = KernelEx(KernelAbstractions.CPU(); layout = ChainLast(), lanes_per_chain = 1)
    ka4_ex = KernelEx(KernelAbstractions.CPU(); layout = ChainLast(), lanes_per_chain = 4)
    ka8_ex = KernelEx(KernelAbstractions.CPU(); layout = ChainLast(), lanes_per_chain = 8)

    # 1. Dense Harmonic (cache_pairs = false/true, trials = 4 and 8, W = 4 and 8)
    for (cache_pairs, trials, kaW_ex) in ((false, 4, ka4_ex), (false, 8, ka4_ex), (false, 8, ka8_ex), (true, 4, ka4_ex))
        s_h = System(HarmonicTrap(1.0), HarmonicInteraction(1.5); N = 6, M = 8, β = 1.0, L = 16.0, seed = 108, initial_extent = 2.0, cache_pairs)
        s_1 = System(HarmonicTrap(1.0), HarmonicInteraction(1.5); N = 6, M = 8, β = 1.0, L = 16.0, seed = 108, initial_extent = 2.0, cache_pairs)
        s_w = System(HarmonicTrap(1.0), HarmonicInteraction(1.5); N = 6, M = 8, β = 1.0, L = 16.0, seed = 108, initial_extent = 2.0, cache_pairs)
        m_dense() = (MultiTryDisplace(1.0; trials), Reshape(4), Permute(4))
        r_h = Replicas(s_h, m_dense(); count = 4, executor = host_ex)
        r_1 = Replicas(s_1, m_dense(); count = 4, executor = ka1_ex)
        r_w = Replicas(s_w, m_dense(); count = 4, executor = kaW_ex)
        thermalise!(r_h; steps = 100, executor = host_ex)
        thermalise!(r_1; steps = 100, executor = ka1_ex)
        thermalise!(r_w; steps = 100, executor = kaW_ex)
        o_h = (ThermodynamicEnergy(s_h),)
        o_1 = (ThermodynamicEnergy(s_1),)
        o_w = (ThermodynamicEnergy(s_w),)
        measure!(r_h, o_h; steps = 150, every = 10, executor = host_ex)
        measure!(r_1, o_1; steps = 150, every = 10, executor = ka1_ex)
        measure!(r_w, o_w; steps = 150, every = 10, executor = kaW_ex)
        @test isapprox(estimate(o_h[1]).mean, estimate(o_w[1]).mean; rtol = 1.0e-12)
        @test isapprox(estimate(o_1[1]).mean, estimate(o_w[1]).mean; rtol = 1.0e-12)
        @test check_invariants(r_w)
    end

    # 2. Short-range Contact + CellList + cache_pairs = false
    s_h = System(NoPotential(), ContactInteraction(0.5; rmax = 1.2, ngrid = 16); N = 16, M = 8, β = 1.0, L = 14.0, dim = 2, seed = 109, cache_pairs = false)
    s_w = System(NoPotential(), ContactInteraction(0.5; rmax = 1.2, ngrid = 16); N = 16, M = 8, β = 1.0, L = 14.0, dim = 2, seed = 109, cache_pairs = false)
    m_contact() = (MultiTryDisplace(0.8; trials = 8), Reshape(4), Permute(4))
    r_h = Replicas(s_h, m_contact(); count = 4, executor = host_ex)
    r_w = Replicas(s_w, m_contact(); count = 4, executor = ka4_ex)
    thermalise!(r_h; steps = 100, executor = host_ex)
    thermalise!(r_w; steps = 100, executor = ka4_ex)
    o_h = (ThermodynamicEnergy(s_h),)
    o_w = (ThermodynamicEnergy(s_w),)
    measure!(r_h, o_h; steps = 150, every = 10, executor = host_ex)
    measure!(r_w, o_w; steps = 150, every = 10, executor = ka4_ex)
    @test isapprox(estimate(o_h[1]).mean, estimate(o_w[1]).mean; rtol = 1.0e-12)
    @test check_invariants(r_w)

    # 3. Hard-core (-Inf rejection in forward and reference trials)
    U_hc = PairPotentialInteraction(HardCorePotential(0.25); rmax = 0.8, ngrid = 16)
    s_hc_h = System(NoPotential(), U_hc; N = 12, M = 6, β = 1.0, L = 8.0, dim = 2, seed = 110, cache_pairs = false)
    s_hc_w = System(NoPotential(), U_hc; N = 12, M = 6, β = 1.0, L = 8.0, dim = 2, seed = 110, cache_pairs = false)
    r_hc_h = Replicas(s_hc_h, (MultiTryDisplace(0.8; trials = 8), Reshape(3)); count = 4, executor = host_ex)
    r_hc_w = Replicas(s_hc_w, (MultiTryDisplace(0.8; trials = 8), Reshape(3)); count = 4, executor = ka4_ex)
    thermalise!(r_hc_h; steps = 100, executor = host_ex)
    thermalise!(r_hc_w; steps = 100, executor = ka4_ex)
    o_hc_h = (ThermodynamicEnergy(s_hc_h),)
    o_hc_w = (ThermodynamicEnergy(s_hc_w),)
    measure!(r_hc_h, o_hc_h; steps = 150, every = 10, executor = host_ex)
    measure!(r_hc_w, o_hc_w; steps = 150, every = 10, executor = ka4_ex)
    @test isapprox(estimate(o_hc_h[1]).mean, estimate(o_hc_w[1]).mean; rtol = 1.0e-12)
    @test check_invariants(r_hc_w)

    # 4. TakahashiImada fallback on workgroup kernel
    s_ti_h = System(HarmonicTrap(1.0), HarmonicInteraction(1.0); N = 4, M = 8, β = 1.0, L = 16.0, action = TakahashiImada(), seed = 111, initial_extent = 2.0, cache_pairs = false)
    s_ti_w = System(HarmonicTrap(1.0), HarmonicInteraction(1.0); N = 4, M = 8, β = 1.0, L = 16.0, action = TakahashiImada(), seed = 111, initial_extent = 2.0, cache_pairs = false)
    r_ti_h = Replicas(s_ti_h, (MultiTryDisplace(1.0; trials = 4), Reshape(4)); count = 4, executor = host_ex)
    r_ti_w = Replicas(s_ti_w, (MultiTryDisplace(1.0; trials = 4), Reshape(4)); count = 4, executor = ka4_ex)
    thermalise!(r_ti_h; steps = 100, executor = host_ex)
    thermalise!(r_ti_w; steps = 100, executor = ka4_ex)
    o_ti_h = (ThermodynamicEnergy(s_ti_h),)
    o_ti_w = (ThermodynamicEnergy(s_ti_w),)
    measure!(r_ti_h, o_ti_h; steps = 150, every = 10, executor = host_ex)
    measure!(r_ti_w, o_ti_w; steps = 150, every = 10, executor = ka4_ex)
    @test isapprox(estimate(o_ti_h[1]).mean, estimate(o_ti_w[1]).mean; rtol = 1.0e-12)
    @test check_invariants(r_ti_w)
end
