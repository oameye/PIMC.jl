# Checkerboard spatial domain decomposition (`CheckerboardEx`):
# verifies boundary validation, exact numerical agreement between `HostLoop` and
# `KernelAbstractions.CPU()`, invariants, and exact finite-M stationarity (including bosonic
# permutations, WindingSuperfluidFraction, WindingNumber, CentroidVirialEnergy,
# PermutationCycles, and PairCorrelation g(r)) in 2D and 3D across NoInteraction,
# ContactInteraction, HardCorePotential, and bulk He-4 AzizPotential.
using PathIntegralMonteCarlo, Test, Adapt, KernelAbstractions
using PathIntegralMonteCarlo: ChainFirst, ChainLast, HostLoop, check_invariants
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
        o_h = (ThermodynamicEnergy(s_h), PairCorrelation(s_h; rmax = 4.0, nbins = 20), DensityITCF(s_h; nmax = 2), DensityITCF(s_h, MomentumGrid(); nmax = 1))
        o_k = (ThermodynamicEnergy(s_k), PairCorrelation(s_k; rmax = 4.0, nbins = 20), DensityITCF(s_k; nmax = 2), DensityITCF(s_k, MomentumGrid(); nmax = 1))
        measure!(r_h, o_h; steps = 20, every = 2, executor = host_ex)
        measure!(r_k, o_k; steps = 20, every = 2, executor = ka_ex)
        @test isapprox(estimate(o_h[1]).mean, estimate(o_k[1]).mean; rtol = 1.0e-12)
        @test isapprox(distribution(o_h[2]).mean, distribution(o_k[2]).mean; rtol = 1.0e-12)
        @test isapprox(distribution(o_h[3]).mean, distribution(o_k[3]).mean; rtol = 1.0e-12)
        @test isapprox(distribution(o_h[4]).mean, distribution(o_k[4]).mean; rtol = 1.0e-12)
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
            DensityITCF(s_bh; nmax = 1),
        )
        o_bk = (
            ThermodynamicEnergy(s_bk),
            CentroidVirialEnergy(s_bk),
            WindingSuperfluidFraction(s_bk),
            WindingNumber(s_bk; wmax = 3),
            PairCorrelation(s_bk; rmax = 8.0, nbins = 20),
            DensityITCF(s_bk; nmax = 1),
        )
        measure!(r_bh, o_bh; steps = 30, every = 2, executor = h_bos)
        measure!(r_bk, o_bk; steps = 30, every = 2, executor = k_bos)
        @test isapprox(estimate(o_bh[1]).mean, estimate(o_bk[1]).mean; rtol = 1.0e-12)
        @test isapprox(estimate(o_bh[2]).mean, estimate(o_bk[2]).mean; rtol = 1.0e-12)
        @test isapprox(estimate(o_bh[3]).mean, estimate(o_bk[3]).mean; atol = 1.0e-12, rtol = 1.0e-12)
        @test isapprox(estimate(o_bh[4]).mean, estimate(o_bk[4]).mean; atol = 1.0e-12, rtol = 1.0e-12)
        @test isapprox(distribution(o_bh[5]).mean, distribution(o_bk[5]).mean; rtol = 1.0e-12)
        @test isapprox(distribution(o_bh[6]).mean, distribution(o_bk[6]).mean; rtol = 1.0e-12)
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

@testset "CheckerboardEx adaptive step tuning" begin
    host_ex = CheckerboardEx(HostLoop(); ncells = 4, worldline_sweeps = 1)
    ka_ex = CheckerboardEx(KernelAbstractions.CPU(); ncells = 4, worldline_sweeps = 1)

    # 1. M >= 2 worldline step tuning: HostLoop vs KernelAbstractions.CPU() exact agreement
    #    and exact finite-M harmonic-trap energy from extreme small and large initial steps.
    exact_ho = 4 * exact_energy_1(1.0, 8, 2)
    for (idx, init_step) in enumerate((0.01, 5.0))
        s_h = System(HarmonicTrap(1.0), NoInteraction(); N = 4, M = 8, β = 1.0, L = 16.0, dim = 2, seed = 600 + idx, initial_extent = 1.5, cache_pairs = false)
        s_k = System(HarmonicTrap(1.0), NoInteraction(); N = 4, M = 8, β = 1.0, L = 16.0, dim = 2, seed = 600 + idx, initial_extent = 1.5, cache_pairs = false)
        r_h = Replicas(s_h, (Displace(init_step), Reshape(4)); count = 4, executor = host_ex)
        r_k = Replicas(s_k, (Displace(init_step), Reshape(4)); count = 4, executor = ka_ex)
        thermalise!(r_h; steps = 300, executor = host_ex)
        thermalise!(r_k; steps = 300, executor = ka_ex)
        o_h = (ThermodynamicEnergy(s_h),)
        o_k = (ThermodynamicEnergy(s_k),)
        measure!(r_h, o_h; steps = 600, every = 2, executor = host_ex)
        measure!(r_k, o_k; steps = 600, every = 2, executor = ka_ex)
        e_h = estimate(o_h[1])
        e_k = estimate(o_k[1])
        @test isapprox(e_h.mean, e_k.mean; rtol = 1.0e-12)
        @test abs(e_k.mean - exact_ho) < 4 * max(e_k.error, replica_error(o_k[1]))
        @test check_invariants(r_k)
    end

    # 2. Verify thermalise! tunes step while measure! keeps step strictly frozen:
    #    identical systems/seeds starting from Displace(0.01) diverge when one runs thermalise!
    #    (tune = true) and the other runs measure! (tune = false) for the same sweep count.
    s_t1 = System(HarmonicTrap(1.0), NoInteraction(); N = 8, M = 4, β = 1.0, L = 16.0, dim = 2, seed = 610, initial_extent = 1.5, cache_pairs = false)
    s_t2 = System(HarmonicTrap(1.0), NoInteraction(); N = 8, M = 4, β = 1.0, L = 16.0, dim = 2, seed = 610, initial_extent = 1.5, cache_pairs = false)
    s_fr = System(HarmonicTrap(1.0), NoInteraction(); N = 8, M = 4, β = 1.0, L = 16.0, dim = 2, seed = 610, initial_extent = 1.5, cache_pairs = false)
    r_t1 = Replicas(s_t1, (Displace(0.01), Reshape(2)); count = 2, executor = host_ex)
    r_t2 = Replicas(s_t2, (Displace(0.01), Reshape(2)); count = 2, executor = ka_ex)
    r_fr = Replicas(s_fr, (Displace(0.01), Reshape(2)); count = 2, executor = ka_ex)
    thermalise!(r_t1; steps = 60, executor = host_ex)
    thermalise!(r_t2; steps = 60, executor = ka_ex)
    measure!(r_fr, (ThermodynamicEnergy(s_fr),); steps = 60, every = 60, executor = ka_ex)
    o_t1 = (ThermodynamicEnergy(s_t1),)
    o_t2 = (ThermodynamicEnergy(s_t2),)
    o_fr = (ThermodynamicEnergy(s_fr),)
    measure!(r_t1, o_t1; steps = 20, every = 2, executor = host_ex)
    measure!(r_t2, o_t2; steps = 20, every = 2, executor = ka_ex)
    measure!(r_fr, o_fr; steps = 20, every = 2, executor = ka_ex)
    @test isapprox(estimate(o_t1[1]).mean, estimate(o_t2[1]).mean; rtol = 1.0e-12)
    @test estimate(o_t2[1]).mean != estimate(o_fr[1]).mean
    @test check_invariants(r_t2)
    @test check_invariants(r_fr)
end

@testset "CheckerboardEx parallel DensityITCF" begin
    # Exact canonical ideal-boson density ITCF on a d-torus (self-contained helper).
    function cb_exact_free_1d_Z(β_eff::Float64, L::Float64, λ::Float64; ncut::Int = 30)
        c = (2π / L)^2 * λ
        return sum(exp(-β_eff * c * n^2) for n in (-ncut):ncut)
    end
    function cb_exact_free_1d_F(m::Int, s::Float64, β_eff::Float64, L::Float64, λ::Float64; ncut::Int = 30)
        c = (2π / L)^2 * λ
        num = sum(exp(-(β_eff - s) * c * n^2 - s * c * (n + m)^2) for n in (-ncut):ncut)
        den = sum(exp(-β_eff * c * n^2) for n in (-ncut):ncut)
        return num / den
    end
    function cb_exact_boson_F(nvec::NTuple{D, Int}, t::Float64, N::Int, β::Float64, L::Float64, λ::Float64) where {D}
        all(iszero, nvec) && return Float64(N)
        Z = ones(Float64, N + 1)
        Z1 = [cb_exact_free_1d_Z(ℓ * β, L, λ)^D for ℓ in 1:N]
        for n in 1:N
            Z[n + 1] = sum(Z1[ℓ] * Z[n - ℓ + 1] for ℓ in 1:n) / n
        end
        total = 0.0
        for ℓ in 1:N
            cycle_sum = 0.0
            for r in 0:(ℓ - 1)
                prod_d = 1.0
                for a in 1:D
                    prod_d *= cb_exact_free_1d_F(nvec[a], r * β + t, ℓ * β, L, λ)
                end
                cycle_sum += prod_d
            end
            total += Z[N - ℓ + 1] * Z1[ℓ] * cycle_sum
        end
        return total / (N * Z[N + 1])
    end
    function cb_exact_shells(D::Int, nmax::Int, times, N::Int, β::Float64, L::Float64, λ::Float64)
        side = 2nmax + 1
        vecs = NTuple{D, Int}[]
        norm2s = Int[]
        for idx in 0:(side^D - 1)
            v = ntuple(a -> mod(div(idx, side^(a - 1)), side) - nmax, D)
            n2 = sum(abs2, v)
            if n2 <= nmax^2
                push!(vecs, v)
                push!(norm2s, n2)
            end
        end
        shells = sort!(unique(norm2s))
        out = zeros(Float64, length(shells), length(times))
        for (si, n2) in enumerate(shells)
            members = [v for (v, m2) in zip(vecs, norm2s) if m2 == n2]
            for (ti, t) in enumerate(times)
                out[si, ti] = sum(cb_exact_boson_F(v, t, N, β, L, λ) for v in members) / length(members)
            end
        end
        return out
    end

    # 1. 2D ideal bosons: exact finite-M F(q, τ) with bosonic bunching F(q != 0, 0) > 1
    N2, M2, β2, L2, λ2 = 4, 8, 2.0, 4.0, 0.5
    ex2 = CheckerboardEx(KernelAbstractions.CPU(); ncells = 4, worldline_sweeps = 1, permute_sweeps = 2, permute_slices = 2)
    s2 = System(NoPotential(), NoInteraction(); N = N2, M = M2, β = β2, L = L2, λ = λ2, dim = 2, seed = 701, cache_pairs = false)
    r2 = Replicas(s2, (Displace(0.5), Reshape(3), Permute(3)); count = 8, executor = ex2)
    thermalise!(r2; steps = 600, executor = ex2)
    F2 = DensityITCF(s2; nmax = 2)
    measure!(r2, (F2,); steps = 4_000, every = 4, executor = ex2)
    res2 = distribution(F2)
    exact2 = cb_exact_shells(2, 2, res2.axis[2], N2, β2, L2, λ2)
    @test all(≈(Float64(N2); atol = 1.0e-12), res2.mean[1, :])
    @test exact2[2, 1] > 1.05
    @test res2.mean[2, 1] > 1.05
    max_z2 = maximum(abs(res2.mean[i, j] - exact2[i, j]) / res2.error[i, j] for i in 2:size(exact2, 1), j in axes(exact2, 2))
    @test max_z2 < 4.0

    # 2. 3D ideal bosons: exact finite-M F(q, τ) with bosonic bunching F(q != 0, 0) > 1
    N3, M3, β3, L3, λ3 = 8, 6, 1.5, 4.0, 0.5
    ex3 = CheckerboardEx(KernelAbstractions.CPU(); ncells = 4, worldline_sweeps = 1, permute_sweeps = 4, permute_slices = 2)
    s3 = System(NoPotential(), NoInteraction(); N = N3, M = M3, β = β3, L = L3, λ = λ3, dim = 3, seed = 702, cache_pairs = false)
    r3 = Replicas(s3, (Displace(0.4), Reshape(2), Permute(2)); count = 8, executor = ex3)
    thermalise!(r3; steps = 600, executor = ex3)
    F3 = DensityITCF(s3; nmax = 1)
    measure!(r3, (F3,); steps = 4_000, every = 4, executor = ex3)
    res3 = distribution(F3)
    exact3 = cb_exact_shells(3, 1, res3.axis[2], N3, β3, L3, λ3)
    @test all(≈(Float64(N3); atol = 1.0e-12), res3.mean[1, :])
    @test exact3[2, 1] > 1.05
    @test res3.mean[2, 1] > 1.05
    max_z3 = maximum(abs(res3.mean[i, j] - exact3[i, j]) / res3.error[i, j] for i in 2:size(exact3, 1), j in axes(exact3, 2))
    @test max_z3 < 4.0

    # 3. Interacting 2D ContactInteraction bosons: CheckerboardEx(CPU()) vs ThreadedEx()
    U_c = ContactInteraction(0.4; rmax = 0.8, ngrid = 20)
    ex_int = CheckerboardEx(KernelAbstractions.CPU(); ncells = 4, worldline_sweeps = 1, permute_sweeps = 2, permute_slices = 1)
    cpu_ex = ThreadedEx()
    s_icb = System(NoPotential(), U_c; N = 6, M = 6, β = 0.8, L = 6.0, λ = 0.5, dim = 2, seed = 703, cache_pairs = false)
    s_irf = System(NoPotential(), U_c; N = 6, M = 6, β = 0.8, L = 6.0, λ = 0.5, dim = 2, seed = 803, cache_pairs = false)
    r_icb = Replicas(s_icb, (Displace(0.6), Reshape(3), Permute(3)); count = 8, executor = ex_int)
    r_irf = Replicas(s_irf, (Displace(0.6), Reshape(3), Permute(3)); count = 8, executor = cpu_ex)
    thermalise!(r_icb; steps = 400, executor = ex_int)
    thermalise!(r_irf; steps = 8_000, executor = cpu_ex)
    F_icb = DensityITCF(s_icb; nmax = 1)
    F_irf = DensityITCF(s_irf; nmax = 1)
    measure!(r_icb, (F_icb,); steps = 3_200, every = 8, executor = ex_int)
    measure!(r_irf, (F_irf,); steps = 40_000, every = 40, executor = cpu_ex)
    res_icb = distribution(F_icb)
    res_irf = distribution(F_irf)
    @test all(≈(6.0; atol = 1.0e-12), res_icb.mean[1, :])
    max_z_int = maximum(
        abs(res_icb.mean[i, j] - res_irf.mean[i, j]) / hypot(res_icb.error[i, j], res_irf.error[i, j])
            for i in 2:size(res_icb.mean, 1), j in axes(res_icb.mean, 2)
    )
    @test max_z_int < 4.0
    @test check_invariants(r_icb)
end
