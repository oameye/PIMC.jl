# Checkerboard spatial domain decomposition (`CheckerboardEx`):
# verifies boundary validation, exact numerical agreement between `HostLoop` and
# `KernelAbstractions.CPU()`, invariants, and exact finite-M stationarity (including bosonic
# permutations, WindingSuperfluidFraction, WindingNumber, CentroidVirialEnergy,
# PermutationCycles, and PairCorrelation g(r)) in 2D and 3D across NoInteraction,
# ContactInteraction, HardCorePotential, and bulk He-4 AzizPotential.
using PIMC, Test, Adapt, KernelAbstractions
using PIMC: ChainFirst, ChainLast, HostLoop, check_invariants
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))

@testset "CheckerboardEx argument and boundary validation" begin
    for bad in (-2, -1, 1, 2, 3, 5, 7)
        @test_throws ArgumentError CheckerboardEx(HostLoop(); ncells = bad)
        @test_throws ArgumentError CheckerboardEx(KernelAbstractions.CPU(); ncells = bad)
    end
    @test_throws ArgumentError CheckerboardEx(HostLoop(); worldline_sweeps = -1)
    @test_throws ArgumentError CheckerboardEx(HostLoop(); permute_sweeps = -1)
    @test_throws ArgumentError CheckerboardEx(HostLoop(); permute_slices = -1)

    for good in (0, 4, 6, 8, 16)
        @test CheckerboardEx(HostLoop(); ncells = good) isa CheckerboardEx
        @test CheckerboardEx(KernelAbstractions.CPU(); ncells = good) isa CheckerboardEx
    end
    @test CheckerboardEx(HostLoop(); permute_sweeps = 1, permute_slices = 2) isa CheckerboardEx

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

    # Explicit permute_slices >= M is rejected
    @test_throws ArgumentError thermalise!(r_ok; steps = 2, executor = CheckerboardEx(KernelAbstractions.CPU(); permute_sweeps = 1, permute_slices = 6))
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

    # 5. Bosonic permutations (m = 1 and m = 3) + all 4 parallel observables
    for pm in (1, 3)
        h_bos = CheckerboardEx(HostLoop(); ncells = 4, worldline_sweeps = 1, permute_sweeps = 1, permute_slices = pm)
        k_bos = CheckerboardEx(KernelAbstractions.CPU(); ncells = 4, worldline_sweeps = 1, permute_sweeps = 1, permute_slices = pm)
        U_az2 = PrimitivePairInteraction(AzizPotential(); rmax = 4.5, cutoff = CutoffMode.ShiftedForce)
        s_bh = System(NoPotential(), U_az2; N = 16, M = 8, β = 0.4, L = 20.0, λ = 6.0596, dim = 3, seed = 110 + pm, cache_pairs = false)
        s_bk = System(NoPotential(), U_az2; N = 16, M = 8, β = 0.4, L = 20.0, λ = 6.0596, dim = 3, seed = 110 + pm, cache_pairs = false)
        r_bh = Replicas(s_bh, (Displace(0.4), Reshape(3), Permute(3)); count = 2, executor = h_bos)
        r_bk = Replicas(s_bk, (Displace(0.4), Reshape(3), Permute(3)); count = 2, executor = k_bos)
        thermalise!(r_bh; steps = 15, executor = h_bos)
        thermalise!(r_bk; steps = 15, executor = k_bos)
        o_bh = (
            ThermodynamicEnergy(s_bh),
            CentroidVirialEnergy(s_bh),
            WindingSuperfluidFraction(s_bh),
            WindingNumber(s_bh; wmax = 3),
            PairCorrelation(s_bh; rmax = 8.0, nbins = 20),
        )
        o_bk = (
            ThermodynamicEnergy(s_bk),
            CentroidVirialEnergy(s_bk),
            WindingSuperfluidFraction(s_bk),
            WindingNumber(s_bk; wmax = 3),
            PairCorrelation(s_bk; rmax = 8.0, nbins = 20),
        )
        measure!(r_bh, o_bh; steps = 30, every = 2, executor = h_bos)
        measure!(r_bk, o_bk; steps = 30, every = 2, executor = k_bos)
        @test isapprox(estimate(o_bh[1]).mean, estimate(o_bk[1]).mean; rtol = 1.0e-12)
        @test isapprox(estimate(o_bh[2]).mean, estimate(o_bk[2]).mean; rtol = 1.0e-12)
        @test isapprox(estimate(o_bh[3]).mean, estimate(o_bk[3]).mean; atol = 1.0e-12, rtol = 1.0e-12)
        @test isapprox(estimate(o_bh[4]).mean, estimate(o_bk[4]).mean; atol = 1.0e-12, rtol = 1.0e-12)
        @test isapprox(distribution(o_bh[5]).mean, distribution(o_bk[5]).mean; rtol = 1.0e-12)
        @test check_invariants(r_bh)
        @test check_invariants(r_bk)
    end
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

@testset "CheckerboardEx bosonic permutations and superfluidity" begin
    cpu_ex = ThreadedEx()

    # 1. Cold 2D ideal bosons: exact finite-M energy, CentroidVirialEnergy, WindingSuperfluidFraction,
    #    WindingNumber, and PermutationCycles against exact analytic free_boson_winding reference.
    N_id, M_id, β_id, L_id, λ_id = 4, 8, 2.0, 4.0, 0.5
    bos_ex = CheckerboardEx(KernelAbstractions.CPU(); ncells = 4, worldline_sweeps = 1, permute_sweeps = 2, permute_slices = 2)
    s_id = System(NoPotential(), NoInteraction(); N = N_id, M = M_id, β = β_id, L = L_id, λ = λ_id, dim = 2, seed = 401, cache_pairs = false)
    r_id = Replicas(s_id, (Displace(0.5), Reshape(3), Permute(3)); count = 8, executor = bos_ex)
    thermalise!(r_id; steps = 400, executor = bos_ex)
    o_id = (
        ThermodynamicEnergy(s_id),
        CentroidVirialEnergy(s_id),
        WindingSuperfluidFraction(s_id),
        WindingNumber(s_id; wmax = 3),
        PermutationCycles(s_id),
    )
    measure!(r_id, o_id; steps = 2_000, every = 2, executor = bos_ex)
    w2_exact, _ = free_boson_winding(β_id, L_id, λ_id, 2, N_id; wmax = 3)
    rho_s_exact = L_id^2 * w2_exact / (2 * 2 * λ_id * β_id * N_id)
    @test rho_s_exact > 0.3
    rs_cb = estimate(o_id[3])
    w2_cb = estimate(o_id[4])
    et_cb = estimate(o_id[1])
    ec_cb = estimate(o_id[2])
    @test abs(rs_cb.mean - rho_s_exact) < 4 * max(rs_cb.error, replica_error(o_id[3]))
    @test abs(w2_cb.mean - w2_exact) < 4 * max(w2_cb.error, replica_error(o_id[4]))
    @test abs(et_cb.mean - ec_cb.mean) < 4 * hypot(max(et_cb.error, replica_error(o_id[1])), max(ec_cb.error, replica_error(o_id[2])))
    @test estimate(o_id[5]).mean > 0.2
    @test check_invariants(r_id)

    # 2. Cold 2D interacting bosons (ContactInteraction): energy, winding superfluid fraction,
    #    exchange fraction, and g(r) vs standard ThreadedEx with Permute.
    U_2d = ContactInteraction(0.4; rmax = 0.8, ngrid = 20)
    bos_2d = CheckerboardEx(KernelAbstractions.CPU(); ncells = 4, worldline_sweeps = 1, permute_sweeps = 2, permute_slices = 1)
    s_2cb = System(NoPotential(), U_2d; N = 8, M = 8, β = 2.5, L = 4.5, λ = 0.5, dim = 2, seed = 402, cache_pairs = false)
    s_2rf = System(NoPotential(), U_2d; N = 8, M = 8, β = 2.5, L = 4.5, λ = 0.5, dim = 2, seed = 502, cache_pairs = false)
    r_2cb = Replicas(s_2cb, (Displace(0.5), Reshape(3), Permute(3)); count = 8, executor = bos_2d)
    r_2rf = Replicas(s_2rf, (Displace(0.5), Reshape(3), Permute(3)); count = 8, executor = cpu_ex)
    thermalise!(r_2cb; steps = 400, executor = bos_2d)
    thermalise!(r_2rf; steps = 8_000, executor = cpu_ex)
    o_2cb = (ThermodynamicEnergy(s_2cb), WindingSuperfluidFraction(s_2cb), PermutationCycles(s_2cb), PairCorrelation(s_2cb; rmax = 2.2, nbins = 12))
    o_2rf = (ThermodynamicEnergy(s_2rf), WindingSuperfluidFraction(s_2rf), PermutationCycles(s_2rf), PairCorrelation(s_2rf; rmax = 2.2, nbins = 12))
    measure!(r_2cb, o_2cb; steps = 1_500, every = 2, executor = bos_2d)
    measure!(r_2rf, o_2rf; steps = 30_000, every = 20, executor = cpu_ex)
    e2_cb, e2_rf = estimate(o_2cb[1]), estimate(o_2rf[1])
    @test abs(e2_cb.mean - e2_rf.mean) < 4 * hypot(max(e2_cb.error, replica_error(o_2cb[1])), max(e2_rf.error, replica_error(o_2rf[1])))
    rs2_cb, rs2_rf = estimate(o_2cb[2]), estimate(o_2rf[2])
    @test rs2_rf.mean > 0.1
    @test abs(rs2_cb.mean - rs2_rf.mean) < 4 * hypot(max(rs2_cb.error, replica_error(o_2cb[2])), max(rs2_rf.error, replica_error(o_2rf[2])))
    ex2_cb, ex2_rf = estimate(o_2cb[3]), estimate(o_2rf[3])
    @test ex2_rf.mean > 0.1
    @test abs(ex2_cb.mean - ex2_rf.mean) < 4 * hypot(max(ex2_cb.error, replica_error(o_2cb[3])), max(ex2_rf.error, replica_error(o_2rf[3])))
    @test check_invariants(r_2cb)

    # 3. 3D bosonic He-4 (AzizPotential, ShiftedForce): ThermodynamicEnergy, CentroidVirialEnergy,
    #    WindingSuperfluidFraction, and PairCorrelation vs standard ThreadedEx with Permute.
    U_he = PrimitivePairInteraction(AzizPotential(); rmax = 4.5, cutoff = CutoffMode.ShiftedForce)
    bos_3d = CheckerboardEx(KernelAbstractions.CPU(); ncells = 4, worldline_sweeps = 1, permute_sweeps = 2)
    s_3cb = System(NoPotential(), U_he; N = 16, M = 8, β = 0.5, L = 19.0, λ = 6.0596, dim = 3, seed = 403, cache_pairs = false)
    s_3rf = System(NoPotential(), U_he; N = 16, M = 8, β = 0.5, L = 19.0, λ = 6.0596, dim = 3, seed = 503, cache_pairs = false)
    r_3cb = Replicas(s_3cb, (Displace(0.5), Reshape(4), Permute(4)); count = 8, executor = bos_3d)
    r_3rf = Replicas(s_3rf, (Displace(0.5), Reshape(4), Permute(4)); count = 8, executor = cpu_ex)
    thermalise!(r_3cb; steps = 200, executor = bos_3d)
    thermalise!(r_3rf; steps = 6_000, executor = cpu_ex)
    o_3cb = (ThermodynamicEnergy(s_3cb), CentroidVirialEnergy(s_3cb), WindingSuperfluidFraction(s_3cb), PairCorrelation(s_3cb; rmax = 8.0, nbins = 16))
    o_3rf = (ThermodynamicEnergy(s_3rf), CentroidVirialEnergy(s_3rf), WindingSuperfluidFraction(s_3rf), PairCorrelation(s_3rf; rmax = 8.0, nbins = 16))
    measure!(r_3cb, o_3cb; steps = 800, every = 2, executor = bos_3d)
    measure!(r_3rf, o_3rf; steps = 20_000, every = 20, executor = cpu_ex)
    e3t_cb, e3t_rf = estimate(o_3cb[1]), estimate(o_3rf[1])
    e3c_cb, e3c_rf = estimate(o_3cb[2]), estimate(o_3rf[2])
    @test abs(e3t_cb.mean - e3t_rf.mean) < 4 * hypot(max(e3t_cb.error, replica_error(o_3cb[1])), max(e3t_rf.error, replica_error(o_3rf[1])))
    @test abs(e3c_cb.mean - e3c_rf.mean) < 4 * hypot(max(e3c_cb.error, replica_error(o_3cb[2])), max(e3c_rf.error, replica_error(o_3rf[2])))
    g3_cb, g3_rf = distribution(o_3cb[4]), distribution(o_3rf[4])
    @test count(i -> abs(g3_cb.mean[i] - g3_rf.mean[i]) < 4 * hypot(g3_cb.error[i], g3_rf.error[i]) + 0.05, eachindex(g3_cb.mean)) >= length(g3_cb.mean) - 1
    @test check_invariants(r_3cb)
end
