# GPU KernelEx tests for EventChainDisplace (lanes_per_chain = 1 and W > 1):
# verifies exact HostLoop vs KernelEx(CPU; lanes_per_chain = 1) numerical agreement,
# deterministic reproducibility and invariants on workgroup-per-chain (lanes_per_chain = 4),
# and exact finite-M stationarity on 2D hard disks, 2D ContactInteraction + CellList,
# 3D liquid He-4 (AzizPotential, ShiftedForce), and GrandCanonical worm + EventChainDisplace.
using PathIntegralMonteCarlo, Test, KernelAbstractions
using PathIntegralMonteCarlo: ChainLast, HostLoop, check_invariants

@testset "EventChainDisplace on KernelEx: HostLoop vs 1t exact agreement" begin
    host_ex = KernelEx(HostLoop(); layout = ChainLast())
    ka1_ex = KernelEx(KernelAbstractions.CPU(); layout = ChainLast(), lanes_per_chain = 1)

    # 1. 3D liquid He-4 (AzizPotential, ShiftedForce): exact short-horizon agreement
    #    (OpenCL/PoCL exp/log differs in the last ULP from libm, which diverges chaotically over
    #    hundreds of steps; full statistical agreement is verified in the next testset).
    U_he = PrimitivePairInteraction(AzizPotential(); rmax = 5.0, cutoff = CutoffMode.ShiftedForce)
    s_hh = System(NoPotential(), U_he; dim = 3, N = 6, M = 4, β = 0.25, L = 12.0, λ = 6.0596, seed = 503, cache_pairs = false)
    s_h1 = System(NoPotential(), U_he; dim = 3, N = 6, M = 4, β = 0.25, L = 12.0, λ = 6.0596, seed = 503, cache_pairs = false)
    r_hh = Replicas(s_hh, (EventChainDisplace(4.0; weight = 6), Reshape(2; weight = 2), Permute(2; weight = 2)); count = 4, executor = host_ex)
    r_h1 = Replicas(s_h1, (EventChainDisplace(4.0; weight = 6), Reshape(2; weight = 2), Permute(2; weight = 2)); count = 4, executor = ka1_ex)
    thermalise!(r_hh; steps = 5, executor = host_ex)
    thermalise!(r_h1; steps = 5, executor = ka1_ex)
    o_hh = (ThermodynamicEnergy(s_hh), CentroidVirialEnergy(s_hh))
    o_h1 = (ThermodynamicEnergy(s_h1), CentroidVirialEnergy(s_h1))
    measure!(r_hh, o_hh; steps = 10, every = 2, executor = host_ex)
    measure!(r_h1, o_h1; steps = 10, every = 2, executor = ka1_ex)
    @test isapprox(estimate(o_hh[1]).mean, estimate(o_h1[1]).mean; rtol = 1.0e-10)
    @test isapprox(estimate(o_hh[2]).mean, estimate(o_h1[2]).mean; rtol = 1.0e-10)
    @test check_invariants(r_h1)

    # 2. GrandCanonical worm + EventChainDisplace (both cache_pairs = false and true)
    ens = GrandCanonical(0.8; capacity = 10)
    for cache_pairs in (false, true)
        s_gh = System(NoPotential(), HarmonicInteraction(0.5); dim = 2, N = 3, M = 4, β = 1.0, L = 6.0, ensemble = ens, seed = 504, cache_pairs)
        s_g1 = System(NoPotential(), HarmonicInteraction(0.5); dim = 2, N = 3, M = 4, β = 1.0, L = 6.0, ensemble = ens, seed = 504, cache_pairs)
        m_gh = (EventChainDisplace(2.5; weight = 4), Reshape(2; weight = 2), OpenClose(2; weight = 2), AdvanceRecede(2; weight = 2), Swap(2; weight = 2))
        m_g1 = (EventChainDisplace(2.5; weight = 4), Reshape(2; weight = 2), OpenClose(2; weight = 2), AdvanceRecede(2; weight = 2), Swap(2; weight = 2))
        r_gh = Replicas(s_gh, m_gh; count = 4, executor = host_ex)
        r_g1 = Replicas(s_g1, m_g1; count = 4, executor = ka1_ex)
        thermalise!(r_gh; steps = 800, executor = host_ex)
        thermalise!(r_g1; steps = 800, executor = ka1_ex)
        o_gh = (ThermodynamicEnergy(s_gh), ParticleNumber(s_gh), CondensateFraction(s_gh, m_gh))
        o_g1 = (ThermodynamicEnergy(s_g1), ParticleNumber(s_g1), CondensateFraction(s_g1, m_g1))
        measure!(r_gh, o_gh; steps = 500, every = 10, executor = host_ex)
        measure!(r_g1, o_g1; steps = 500, every = 10, executor = ka1_ex)
        @test isapprox(estimate(o_gh[1]).mean, estimate(o_g1[1]).mean; rtol = 1.0e-12)
        @test isapprox(estimate(o_gh[2]).mean, estimate(o_g1[2]).mean; rtol = 1.0e-12)
        @test isapprox(estimate(o_gh[3]).mean, estimate(o_g1[3]).mean; rtol = 1.0e-12)
        @test check_invariants(r_g1)
    end
end

@testset "EventChainDisplace on KernelEx: workgroup-per-chain (W = 4) stationarity & invariants" begin
    host_ex = KernelEx(HostLoop(); layout = ChainLast())
    ka4_ex = KernelEx(KernelAbstractions.CPU(); layout = ChainLast(), lanes_per_chain = 4)

    # 1. 2D hard disks: HostLoop vs 4w stationarity + determinism
    U_hc2 = PathIntegralMonteCarlo.prepare_interaction(
        PairPotentialInteraction(HardCorePotential(0.3); rmax = 1.5, ngrid = 30, nangle = 10, nsquare = 8),
        2, 0.25, 0.5,
    )
    s_1 = System(NoPotential(), U_hc2; dim = 2, N = 6, M = 4, β = 1.0, L = 5.0, seed = 601, cache_pairs = false)
    s_w = System(NoPotential(), U_hc2; dim = 2, N = 6, M = 4, β = 1.0, L = 5.0, seed = 602, cache_pairs = false)
    s_w2 = System(NoPotential(), U_hc2; dim = 2, N = 6, M = 4, β = 1.0, L = 5.0, seed = 602, cache_pairs = false)
    r_1 = Replicas(s_1, (EventChainDisplace(2.5; weight = 6), Reshape(2; weight = 2), Permute(2; weight = 2)); count = 8, executor = host_ex)
    r_w = Replicas(s_w, (EventChainDisplace(2.5; weight = 6), Reshape(2; weight = 2), Permute(2; weight = 2)); count = 8, executor = ka4_ex)
    r_w2 = Replicas(s_w2, (EventChainDisplace(2.5; weight = 6), Reshape(2; weight = 2), Permute(2; weight = 2)); count = 8, executor = ka4_ex)
    thermalise!(r_1; steps = 2_000, executor = host_ex)
    thermalise!(r_w; steps = 2_000, executor = ka4_ex)
    thermalise!(r_w2; steps = 2_000, executor = ka4_ex)
    o_1 = (E = ThermodynamicEnergy(s_1), R = PairDistance(s_1))
    o_w = (E = ThermodynamicEnergy(s_w), R = PairDistance(s_w))
    o_w2 = (E = ThermodynamicEnergy(s_w2), R = PairDistance(s_w2))
    measure!(r_1, o_1; steps = 5_000, every = 10, executor = host_ex)
    measure!(r_w, o_w; steps = 5_000, every = 10, executor = ka4_ex)
    measure!(r_w2, o_w2; steps = 5_000, every = 10, executor = ka4_ex)
    @test check_invariants(r_w)
    @test estimate(o_w.E).mean == estimate(o_w2.E).mean
    @test estimate(o_w.R).mean == estimate(o_w2.R).mean
    for k in keys(o_1)
        e1, ew = estimate(o_1[k]), estimate(o_w[k])
        @test abs(e1.mean - ew.mean) / hypot(e1.error, ew.error) < 3.5
    end

    # 2. 2D ContactInteraction + active CellList: HostLoop vs 4w stationarity
    U_c2 = PathIntegralMonteCarlo.prepare_interaction(ContactInteraction(1.5; rmax = 1.2, ngrid = 24), 2, 0.25, 0.5)
    s_c1 = System(NoPotential(), U_c2; dim = 2, N = 10, M = 4, β = 1.0, L = 12.0, seed = 607, cache_pairs = false)
    s_cw = System(NoPotential(), U_c2; dim = 2, N = 10, M = 4, β = 1.0, L = 12.0, seed = 608, cache_pairs = false)
    r_c1 = Replicas(s_c1, (EventChainDisplace(3.0; weight = 6), Reshape(2; weight = 2), Permute(2; weight = 2)); count = 8, executor = host_ex)
    r_cw = Replicas(s_cw, (EventChainDisplace(3.0; weight = 6), Reshape(2; weight = 2), Permute(2; weight = 2)); count = 8, executor = ka4_ex)
    thermalise!(r_c1; steps = 1_500, executor = host_ex)
    thermalise!(r_cw; steps = 1_500, executor = ka4_ex)
    o_c1 = (E = ThermodynamicEnergy(s_c1), R = PairDistance(s_c1))
    o_cw = (E = ThermodynamicEnergy(s_cw), R = PairDistance(s_cw))
    measure!(r_c1, o_c1; steps = 3_000, every = 10, executor = host_ex)
    measure!(r_cw, o_cw; steps = 3_000, every = 10, executor = ka4_ex)
    @test check_invariants(r_cw)
    for k in keys(o_c1)
        e1, ew = estimate(o_c1[k]), estimate(o_cw[k])
        @test abs(e1.mean - ew.mean) / hypot(e1.error, ew.error) < 3.5
    end

    # 3. 3D liquid He-4 (AzizPotential, ShiftedForce): HostLoop vs 4w stationarity
    U_he = PrimitivePairInteraction(AzizPotential(); rmax = 5.0, cutoff = CutoffMode.ShiftedForce)
    s_he1 = System(NoPotential(), U_he; dim = 3, N = 6, M = 4, β = 0.25, L = 12.0, λ = 6.0596, seed = 603, cache_pairs = false)
    s_hew = System(NoPotential(), U_he; dim = 3, N = 6, M = 4, β = 0.25, L = 12.0, λ = 6.0596, seed = 604, cache_pairs = false)
    r_he1 = Replicas(s_he1, (EventChainDisplace(4.0; weight = 6), Reshape(2; weight = 2), Permute(2; weight = 2)); count = 8, executor = host_ex)
    r_hew = Replicas(s_hew, (EventChainDisplace(4.0; weight = 6), Reshape(2; weight = 2), Permute(2; weight = 2)); count = 8, executor = ka4_ex)
    thermalise!(r_he1; steps = 2_000, executor = host_ex)
    thermalise!(r_hew; steps = 2_000, executor = ka4_ex)
    o_he1 = (E = ThermodynamicEnergy(s_he1), Ev = CentroidVirialEnergy(s_he1))
    o_hew = (E = ThermodynamicEnergy(s_hew), Ev = CentroidVirialEnergy(s_hew))
    measure!(r_he1, o_he1; steps = 5_000, every = 10, executor = host_ex)
    measure!(r_hew, o_hew; steps = 5_000, every = 10, executor = ka4_ex)
    @test check_invariants(r_hew)
    for k in keys(o_he1)
        e1, ew = estimate(o_he1[k]), estimate(o_hew[k])
        @test abs(e1.mean - ew.mean) / hypot(e1.error, ew.error) < 3.5
    end

    # 4. GrandCanonical worm + EventChainDisplace + CellList: HostLoop vs 4w stationarity
    ens = GrandCanonical(0.8; capacity = 16)
    s_g1 = System(NoPotential(), U_hc2; dim = 2, N = 4, M = 4, β = 1.0, L = 6.0, ensemble = ens, seed = 605, cache_pairs = false)
    s_gw = System(NoPotential(), U_hc2; dim = 2, N = 4, M = 4, β = 1.0, L = 6.0, ensemble = ens, seed = 606, cache_pairs = false)
    m_g1 = (EventChainDisplace(3.0; weight = 4), Reshape(2; weight = 2), OpenClose(2; weight = 2), AdvanceRecede(2; weight = 2), Swap(2; weight = 2))
    m_gw = (EventChainDisplace(3.0; weight = 4), Reshape(2; weight = 2), OpenClose(2; weight = 2), AdvanceRecede(2; weight = 2), Swap(2; weight = 2))
    r_g1 = Replicas(s_g1, m_g1; count = 8, executor = host_ex)
    r_gw = Replicas(s_gw, m_gw; count = 8, executor = ka4_ex)
    thermalise!(r_g1; steps = 3_000, executor = host_ex)
    thermalise!(r_gw; steps = 3_000, executor = ka4_ex)
    o_g1 = (E = ThermodynamicEnergy(s_g1), N = ParticleNumber(s_g1), CF = CondensateFraction(s_g1, m_g1), W = WindingSuperfluidFraction(s_g1))
    o_gw = (E = ThermodynamicEnergy(s_gw), N = ParticleNumber(s_gw), CF = CondensateFraction(s_gw, m_gw), W = WindingSuperfluidFraction(s_gw))
    measure!(r_g1, o_g1; steps = 8_000, every = 10, executor = host_ex)
    measure!(r_gw, o_gw; steps = 8_000, every = 10, executor = ka4_ex)
    @test check_invariants(r_gw)
    for k in keys(o_g1)
        e1, ew = estimate(o_g1[k]), estimate(o_gw[k])
        @test abs(e1.mean - ew.mean) / hypot(e1.error, ew.error) < 3.5
    end
end
