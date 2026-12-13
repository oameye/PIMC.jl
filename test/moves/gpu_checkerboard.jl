# Checkerboard spatial domain decomposition (`CheckerboardEx`):
# verifies boundary validation, exact numerical agreement between `HostLoop` and
# `KernelAbstractions.CPU()`, invariants, and exact finite-M stationarity (energy and pair
# correlation g(r)) in 2D and 3D across ContactInteraction, HardCorePotential, and bulk He-4
# AzizPotential (CutoffMode.ShiftedForce).
using PIMC, Test, Adapt, KernelAbstractions
using PIMC: ChainFirst, ChainLast, HostLoop, check_invariants
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))

@testset "CheckerboardEx argument and boundary validation" begin
    for bad in (-2, -1, 1, 2, 3, 5, 7)
        @test_throws ArgumentError CheckerboardEx(HostLoop(); ncells = bad)
        @test_throws ArgumentError CheckerboardEx(KernelAbstractions.CPU(); ncells = bad)
    end
    @test_throws ArgumentError CheckerboardEx(HostLoop(); worldline_sweeps = -1)

    for good in (0, 4, 6, 8, 16)
        @test CheckerboardEx(HostLoop(); ncells = good) isa CheckerboardEx
        @test CheckerboardEx(KernelAbstractions.CPU(); ncells = good) isa CheckerboardEx
    end

    ex = CheckerboardEx(KernelAbstractions.CPU())

    # Infinite-range interaction is rejected
    s_harm = System(HarmonicTrap(1.0), HarmonicInteraction(1.0); N = 4, M = 6, β = 1.0, L = 12.0, seed = 1, cache_pairs = false)
    r_harm = Replicas(s_harm, (Displace(0.5), Reshape(2)); count = 1, executor = ex)
    @test_throws ArgumentError thermalise!(r_harm; steps = 2, executor = ex)

    # TakahashiImada is rejected
    U_c = ContactInteraction(0.5; rmax = 1.2, ngrid = 16)
    s_ti = System(NoPotential(), U_c; N = 4, M = 6, β = 1.0, L = 10.0, dim = 2, action = TakahashiImada(), seed = 2, cache_pairs = false)
    r_ti = Replicas(s_ti, (Displace(0.5), Reshape(2)); count = 1, executor = ex)
    @test_throws ArgumentError thermalise!(r_ti; steps = 2, executor = ex)

    # GrandCanonical is rejected
    s_gc = System(NoPotential(), U_c; N = 4, M = 6, β = 1.0, L = 10.0, dim = 2, ensemble = GrandCanonical(0.0; capacity = 12), seed = 3, cache_pairs = false)
    r_gc = Replicas(s_gc, worm_moves(s_gc); count = 1, executor = ex)
    @test_throws ArgumentError thermalise!(r_gc; steps = 2, executor = ex)

    # Box too small for 4 cells of width > r_cut
    s_small = System(NoPotential(), U_c; N = 4, M = 6, β = 1.0, L = 4.0, dim = 2, seed = 4, cache_pairs = false)
    r_small = Replicas(s_small, (Displace(0.5), Reshape(2)); count = 1, executor = ex)
    @test_throws ArgumentError thermalise!(r_small; steps = 2, executor = ex)

    # Explicit ncells too fine (L / ncells <= r_cut)
    s_ok = System(NoPotential(), U_c; N = 8, M = 6, β = 1.0, L = 10.0, dim = 2, seed = 5, cache_pairs = false)
    r_ok = Replicas(s_ok, (Displace(0.5), Reshape(2)); count = 1, executor = ex)
    @test_throws ArgumentError thermalise!(r_ok; steps = 2, executor = CheckerboardEx(KernelAbstractions.CPU(); ncells = 10))
end

@testset "CheckerboardEx HostLoop matches KernelAbstractions.CPU()" begin
    for ws in (0, 1)
        host_ex = CheckerboardEx(HostLoop(); ncells = 4, worldline_sweeps = ws)
        ka_ex = CheckerboardEx(KernelAbstractions.CPU(); ncells = 4, worldline_sweeps = ws)

        # 1. 2D ContactInteraction
        U_c = ContactInteraction(0.5; rmax = 1.2, ngrid = 16)
        s_h = System(NoPotential(), U_c; N = 16, M = 8, β = 1.0, L = 10.0, dim = 2, seed = 101 + ws, cache_pairs = false)
        s_k = System(NoPotential(), U_c; N = 16, M = 8, β = 1.0, L = 10.0, dim = 2, seed = 101 + ws, cache_pairs = false)
        r_h = Replicas(s_h, (Displace(0.4), Reshape(2)); count = 2, executor = host_ex)
        r_k = Replicas(s_k, (Displace(0.4), Reshape(2)); count = 2, executor = ka_ex)
        thermalise!(r_h; steps = 10, executor = host_ex)
        thermalise!(r_k; steps = 10, executor = ka_ex)
        o_h = (ThermodynamicEnergy(s_h), PairCorrelation(s_h; rmax = 4.0, nbins = 20))
        o_k = (ThermodynamicEnergy(s_k), PairCorrelation(s_k; rmax = 4.0, nbins = 20))
        measure!(r_h, o_h; steps = 20, every = 2, executor = host_ex)
        measure!(r_k, o_k; steps = 20, every = 2, executor = ka_ex)
        @test isapprox(estimate(o_h[1]).mean, estimate(o_k[1]).mean; rtol = 1.0e-12)
        @test isapprox(distribution(o_h[2]).mean, distribution(o_k[2]).mean; rtol = 1.0e-12)
        @test check_invariants(r_h)
        @test check_invariants(r_k)
    end

    # 2. 3D HardCorePotential (-Inf rejection)
    host_ex = CheckerboardEx(HostLoop(); ncells = 4, worldline_sweeps = 1)
    ka_ex = CheckerboardEx(KernelAbstractions.CPU(); ncells = 4, worldline_sweeps = 1)
    U_hc = PairPotentialInteraction(HardCorePotential(0.3); rmax = 1.0, ngrid = 16)
    s_h = System(NoPotential(), U_hc; N = 12, M = 6, β = 0.5, L = 6.0, dim = 3, seed = 103, cache_pairs = false)
    s_k = System(NoPotential(), U_hc; N = 12, M = 6, β = 0.5, L = 6.0, dim = 3, seed = 103, cache_pairs = false)
    r_h = Replicas(s_h, (Displace(0.3), Reshape(2)); count = 2, executor = host_ex)
    r_k = Replicas(s_k, (Displace(0.3), Reshape(2)); count = 2, executor = ka_ex)
    thermalise!(r_h; steps = 10, executor = host_ex)
    thermalise!(r_k; steps = 10, executor = ka_ex)
    o_h = (ThermodynamicEnergy(s_h),)
    o_k = (ThermodynamicEnergy(s_k),)
    measure!(r_h, o_h; steps = 20, every = 2, executor = host_ex)
    measure!(r_k, o_k; steps = 20, every = 2, executor = ka_ex)
    @test isapprox(estimate(o_h[1]).mean, estimate(o_k[1]).mean; rtol = 1.0e-12)
    @test check_invariants(r_k)

    # 3. 3D AzizPotential with PrimitivePairInteraction (CutoffMode.ShiftedForce)
    U_az = PrimitivePairInteraction(AzizPotential(); rmax = 4.5, cutoff = CutoffMode.ShiftedForce)
    s_ah = System(NoPotential(), U_az; N = 16, M = 6, β = 0.25, L = 20.0, λ = 6.0596, dim = 3, seed = 104, cache_pairs = false)
    s_ak = System(NoPotential(), U_az; N = 16, M = 6, β = 0.25, L = 20.0, λ = 6.0596, dim = 3, seed = 104, cache_pairs = false)
    r_ah = Replicas(s_ah, (Displace(0.4), Reshape(2)); count = 2, executor = host_ex)
    r_ak = Replicas(s_ak, (Displace(0.4), Reshape(2)); count = 2, executor = ka_ex)
    thermalise!(r_ah; steps = 10, executor = host_ex)
    thermalise!(r_ak; steps = 10, executor = ka_ex)
    o_ah = (ThermodynamicEnergy(s_ah),)
    o_ak = (ThermodynamicEnergy(s_ak),)
    measure!(r_ah, o_ah; steps = 20, every = 2, executor = host_ex)
    measure!(r_ak, o_ak; steps = 20, every = 2, executor = ka_ex)
    @test isapprox(estimate(o_ah[1]).mean, estimate(o_ak[1]).mean; rtol = 1.0e-12)
    @test check_invariants(r_ak)

    # 4. Odd M = 5 (3-group time-slice scheduling)
    U_odd = ContactInteraction(0.5; rmax = 1.2, ngrid = 16)
    s_ch = System(NoPotential(), U_odd; N = 12, M = 5, β = 1.0, L = 10.0, dim = 2, seed = 105, cache_pairs = false)
    s_ck = System(NoPotential(), U_odd; N = 12, M = 5, β = 1.0, L = 10.0, dim = 2, seed = 105, cache_pairs = false)
    r_ch = Replicas(s_ch, (Displace(0.5),); count = 2, executor = host_ex)
    r_ck = Replicas(s_ck, (Displace(0.5),); count = 2, executor = ka_ex)
    thermalise!(r_ch; steps = 10, executor = host_ex)
    thermalise!(r_ck; steps = 10, executor = ka_ex)
    o_ch = (ThermodynamicEnergy(s_ch),)
    o_ck = (ThermodynamicEnergy(s_ck),)
    measure!(r_ch, o_ch; steps = 20, every = 2, executor = host_ex)
    measure!(r_ck, o_ck; steps = 20, every = 2, executor = ka_ex)
    @test isapprox(estimate(o_ch[1]).mean, estimate(o_ck[1]).mean; rtol = 1.0e-12)
    @test check_invariants(r_ck)
end

@testset "CheckerboardEx exact finite-M stationarity" begin
    ka_ex = CheckerboardEx(KernelAbstractions.CPU(); ncells = 4, worldline_sweeps = 1)
    cpu_ex = ThreadedEx()

    # 1. Exact finite-M 2D HarmonicTrap + NoInteraction (analytic reference)
    s_ho = System(HarmonicTrap(1.0), NoInteraction(); N = 3, M = 8, β = 1.0, L = 16.0, dim = 2, seed = 201, initial_extent = 1.5, cache_pairs = false)
    r_ho = Replicas(s_ho, (Displace(0.6), Reshape(4)); count = 8, executor = ka_ex)
    thermalise!(r_ho; steps = 200, executor = ka_ex)
    o_ho = (ThermodynamicEnergy(s_ho),)
    measure!(r_ho, o_ho; steps = 800, every = 2, executor = ka_ex)
    exact_ho = 3 * exact_energy_1(1.0, 8, 2)
    e_ho = estimate(o_ho[1])
    @test abs(e_ho.mean - exact_ho) < 4 * max(e_ho.error, replica_error(o_ho[1]))
    @test check_invariants(r_ho)

    # 2. 2D ContactInteraction: energy and g(r) vs standard serial/threaded System
    U_c = ContactInteraction(0.8; rmax = 1.2, ngrid = 24)
    s_cb = System(NoPotential(), U_c; N = 12, M = 6, β = 0.8, L = 8.0, dim = 2, seed = 202, cache_pairs = false)
    s_ref = System(NoPotential(), U_c; N = 12, M = 6, β = 0.8, L = 8.0, dim = 2, seed = 302, cache_pairs = false)
    r_cb = Replicas(s_cb, (Displace(0.5), Reshape(3)); count = 8, executor = ka_ex)
    r_ref = Replicas(s_ref, (Displace(0.5), Reshape(3)); count = 8, executor = cpu_ex)
    thermalise!(r_cb; steps = 150, executor = ka_ex)
    thermalise!(r_ref; steps = 4_000, executor = cpu_ex)
    o_cb = (ThermodynamicEnergy(s_cb), PairCorrelation(s_cb; rmax = 3.5, nbins = 14))
    o_ref = (ThermodynamicEnergy(s_ref), PairCorrelation(s_ref; rmax = 3.5, nbins = 14))
    measure!(r_cb, o_cb; steps = 600, every = 2, executor = ka_ex)
    measure!(r_ref, o_ref; steps = 16_000, every = 20, executor = cpu_ex)
    e_cb, e_ref = estimate(o_cb[1]), estimate(o_ref[1])
    σ_e = hypot(max(e_cb.error, replica_error(o_cb[1])), max(e_ref.error, replica_error(o_ref[1])))
    @test abs(e_cb.mean - e_ref.mean) < 4 * σ_e
    g_cb, g_ref = distribution(o_cb[2]), distribution(o_ref[2])
    @test count(i -> abs(g_cb.mean[i] - g_ref.mean[i]) < 4 * hypot(g_cb.error[i], g_ref.error[i]) + 0.05, eachindex(g_cb.mean)) >= length(g_cb.mean) - 1
    @test check_invariants(r_cb)

    # 3. 3D HardCorePotential: energy and g(r) vs standard System
    U_hc = PairPotentialInteraction(HardCorePotential(0.4); rmax = 1.2, ngrid = 24)
    s_hcb = System(NoPotential(), U_hc; N = 12, M = 4, β = 0.5, L = 6.0, dim = 3, seed = 203, cache_pairs = false)
    s_href = System(NoPotential(), U_hc; N = 12, M = 4, β = 0.5, L = 6.0, dim = 3, seed = 303, cache_pairs = false)
    r_hcb = Replicas(s_hcb, (Displace(0.4), Reshape(2)); count = 8, executor = ka_ex)
    r_href = Replicas(s_href, (Displace(0.4), Reshape(2)); count = 8, executor = cpu_ex)
    thermalise!(r_hcb; steps = 150, executor = ka_ex)
    thermalise!(r_href; steps = 4_000, executor = cpu_ex)
    o_hcb = (ThermodynamicEnergy(s_hcb), PairCorrelation(s_hcb; rmax = 2.8, nbins = 14))
    o_href = (ThermodynamicEnergy(s_href), PairCorrelation(s_href; rmax = 2.8, nbins = 14))
    measure!(r_hcb, o_hcb; steps = 500, every = 2, executor = ka_ex)
    measure!(r_href, o_href; steps = 14_000, every = 20, executor = cpu_ex)
    eh_cb, eh_ref = estimate(o_hcb[1]), estimate(o_href[1])
    σ_eh = hypot(max(eh_cb.error, replica_error(o_hcb[1])), max(eh_ref.error, replica_error(o_href[1])))
    @test abs(eh_cb.mean - eh_ref.mean) < 4 * σ_eh
    gh_cb, gh_ref = distribution(o_hcb[2]), distribution(o_href[2])
    @test count(i -> abs(gh_cb.mean[i] - gh_ref.mean[i]) < 4 * hypot(gh_cb.error[i], gh_ref.error[i]) + 0.05, eachindex(gh_cb.mean)) >= length(gh_cb.mean) - 1
    @test check_invariants(r_hcb)

    # 4. 3D bulk He-4 AzizPotential (PrimitivePairInteraction, CutoffMode.ShiftedForce)
    U_az = PrimitivePairInteraction(AzizPotential(); rmax = 4.5, cutoff = CutoffMode.ShiftedForce)
    s_acb = System(NoPotential(), U_az; N = 16, M = 4, β = 0.2, L = 19.0, λ = 6.0596, dim = 3, seed = 204, cache_pairs = false)
    s_aref = System(NoPotential(), U_az; N = 16, M = 4, β = 0.2, L = 19.0, λ = 6.0596, dim = 3, seed = 304, cache_pairs = false)
    r_acb = Replicas(s_acb, (Displace(0.5), Reshape(2)); count = 8, executor = ka_ex)
    r_aref = Replicas(s_aref, (Displace(0.5), Reshape(2)); count = 8, executor = cpu_ex)
    thermalise!(r_acb; steps = 150, executor = ka_ex)
    thermalise!(r_aref; steps = 4_000, executor = cpu_ex)
    o_acb = (ThermodynamicEnergy(s_acb), PairCorrelation(s_acb; rmax = 8.0, nbins = 16))
    o_aref = (ThermodynamicEnergy(s_aref), PairCorrelation(s_aref; rmax = 8.0, nbins = 16))
    measure!(r_acb, o_acb; steps = 500, every = 2, executor = ka_ex)
    measure!(r_aref, o_aref; steps = 14_000, every = 20, executor = cpu_ex)
    ea_cb, ea_ref = estimate(o_acb[1]), estimate(o_aref[1])
    σ_ea = hypot(max(ea_cb.error, replica_error(o_acb[1])), max(ea_ref.error, replica_error(o_aref[1])))
    @test abs(ea_cb.mean - ea_ref.mean) < 4 * σ_ea
    ga_cb, ga_ref = distribution(o_acb[2]), distribution(o_aref[2])
    @test count(i -> abs(ga_cb.mean[i] - ga_ref.mean[i]) < 4 * hypot(ga_cb.error[i], ga_ref.error[i]) + 0.05, eachindex(ga_cb.mean)) >= length(ga_cb.mean) - 1
    @test check_invariants(r_acb)
end
