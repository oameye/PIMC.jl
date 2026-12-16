# Checkerboard spatial domain decomposition (CheckerboardEx) on HostLoop:
# argument and boundary validation, and exact finite-M harmonic-trap stationarity.
# (KernelAbstractions.CPU() parity is in test/gpu/smoke.jl and test/gpu/checkerboard.jl.)
using PathIntegralMonteCarlo, Test
using PathIntegralMonteCarlo: HostLoop, check_invariants
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))

@testset "CheckerboardEx argument and boundary validation" begin
    for bad in (-2, -1, 1, 2, 3, 5, 7)
        @test_throws ArgumentError CheckerboardEx(HostLoop(); ncells = bad)
    end
    @test_throws ArgumentError CheckerboardEx(HostLoop(); worldline_sweeps = -1)
    @test_throws ArgumentError CheckerboardEx(HostLoop(); permute_sweeps = -1)
    @test_throws ArgumentError CheckerboardEx(HostLoop(); permute_slices = -1)

    for good in (0, 4, 6, 8, 16)
        @test CheckerboardEx(HostLoop(); ncells = good) isa CheckerboardEx
    end
    @test CheckerboardEx(HostLoop(); permute_sweeps = 1, permute_slices = 2) isa CheckerboardEx

    ex = CheckerboardEx(HostLoop())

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
    @test_throws ArgumentError thermalise!(r_ok; steps = 2, executor = CheckerboardEx(HostLoop(); ncells = 10))

    # Explicit permute_slices >= M is rejected
    @test_throws ArgumentError thermalise!(r_ok; steps = 2, executor = CheckerboardEx(HostLoop(); permute_sweeps = 1, permute_slices = 6))

    # Non-HostLoop backend without loaded extension throws ArgumentError (not MethodError)
    ex_dummy = CheckerboardEx(:fake_backend)
    @test_throws ArgumentError thermalise!(r_ok; steps = 2, executor = ex_dummy)
    @test_throws ArgumentError measure!(r_ok, (ThermodynamicEnergy(s_ok),); steps = 2, every = 1, executor = ex_dummy)
end

@testset "CheckerboardEx(HostLoop()) exact finite-M harmonic trap" begin
    ex = CheckerboardEx(HostLoop(); ncells = 4, worldline_sweeps = 1)
    s = System(HarmonicTrap(1.0), NoInteraction(); N = 3, M = 8, β = 1.0, L = 16.0, dim = 2, seed = 201, initial_extent = 1.5, cache_pairs = false)
    r = Replicas(s, (Displace(0.6), Reshape(4)); count = 8, executor = ex)
    thermalise!(r; steps = 200, executor = ex)
    o = (ThermodynamicEnergy(s),)
    measure!(r, o; steps = 800, every = 2, executor = ex)
    exact_ho = 3 * exact_energy_1(1.0, 8, 2)
    e = estimate(o[1])
    @test abs(e.mean - exact_ho) < 4 * max(e.error, replica_error(o[1]))
    @test check_invariants(r)
end

@testset "CheckerboardEx(HostLoop()) bosonic permutations and superfluidity" begin
    N_id, M_id, β_id, L_id, λ_id = 4, 8, 2.0, 4.0, 0.5
    bos_ex = CheckerboardEx(HostLoop(); ncells = 4, worldline_sweeps = 1, permute_sweeps = 2, permute_slices = 2)
    s_id = System(NoPotential(), NoInteraction(); N = N_id, M = M_id, β = β_id, L = L_id, λ = λ_id, dim = 2, seed = 401, cache_pairs = false)
    r_id = Replicas(s_id, (Displace(0.5), Reshape(3), Permute(3)); count = 8, executor = bos_ex)
    thermalise!(r_id; steps = 300, executor = bos_ex)
    o_id = (
        ThermodynamicEnergy(s_id),
        CentroidVirialEnergy(s_id),
        WindingSuperfluidFraction(s_id),
        WindingNumber(s_id; wmax = 3),
        PermutationCycles(s_id),
    )
    measure!(r_id, o_id; steps = 1_500, every = 2, executor = bos_ex)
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
end

@testset "CheckerboardEx(HostLoop()) adaptive step tuning freezes during measure!" begin
    host_ex = CheckerboardEx(HostLoop(); ncells = 4, worldline_sweeps = 1)
    s_t = System(HarmonicTrap(1.0), NoInteraction(); N = 8, M = 4, β = 1.0, L = 16.0, dim = 2, seed = 610, initial_extent = 1.5, cache_pairs = false)
    s_fr = System(HarmonicTrap(1.0), NoInteraction(); N = 8, M = 4, β = 1.0, L = 16.0, dim = 2, seed = 610, initial_extent = 1.5, cache_pairs = false)
    r_t = Replicas(s_t, (Displace(0.01), Reshape(2)); count = 2, executor = host_ex)
    r_fr = Replicas(s_fr, (Displace(0.01), Reshape(2)); count = 2, executor = host_ex)
    thermalise!(r_t; steps = 60, executor = host_ex)
    measure!(r_fr, (ThermodynamicEnergy(s_fr),); steps = 60, every = 60, executor = host_ex)
    o_t = (ThermodynamicEnergy(s_t),)
    o_fr = (ThermodynamicEnergy(s_fr),)
    measure!(r_t, o_t; steps = 20, every = 2, executor = host_ex)
    measure!(r_fr, o_fr; steps = 20, every = 2, executor = host_ex)
    @test estimate(o_t[1]).mean != estimate(o_fr[1]).mean
    @test check_invariants(r_t)
    @test check_invariants(r_fr)
end

@testset "CheckerboardEx(HostLoop()) CentroidVirialEnergy on exact pair propagators" begin
    ex = CheckerboardEx(HostLoop(); ncells = 4, worldline_sweeps = 1)
    ref_ex = ThreadedEx()

    # 2D ContactInteraction
    U_c = ContactInteraction(1.5; rmax = 2.0, ngrid = 48)
    s_cb = System(NoPotential(), U_c; N = 6, M = 16, β = 0.8, L = 9.0, dim = 2, λ = 0.5, seed = 701, cache_pairs = false)
    s_rf = System(NoPotential(), U_c; N = 6, M = 16, β = 0.8, L = 9.0, dim = 2, λ = 0.5, seed = 801, cache_pairs = false)
    r_cb = Replicas(s_cb, (Displace(0.5), Reshape(4)); count = 8, executor = ex)
    r_rf = Replicas(s_rf, (Displace(0.5), Reshape(4)); count = 8, executor = ref_ex)
    thermalise!(r_cb; steps = 150, executor = ex)
    thermalise!(r_rf; steps = 3_000, executor = ref_ex)
    o_cb = (ThermodynamicEnergy(s_cb), CentroidVirialEnergy(s_cb))
    o_rf = (ThermodynamicEnergy(s_rf), CentroidVirialEnergy(s_rf))
    measure!(r_cb, o_cb; steps = 500, every = 2, executor = ex)
    measure!(r_rf, o_rf; steps = 12_000, every = 16, executor = ref_ex)
    ec_cb, ec_rf = estimate(o_cb[2]), estimate(o_rf[2])
    et_cb = estimate(o_cb[1])
    @test isfinite(ec_cb.mean)
    @test abs(ec_cb.mean - ec_rf.mean) < 4 * hypot(max(ec_cb.error, replica_error(o_cb[2])), max(ec_rf.error, replica_error(o_rf[2])))
    @test abs(ec_cb.mean - et_cb.mean) < 4 * hypot(max(ec_cb.error, replica_error(o_cb[2])), max(et_cb.error, replica_error(o_cb[1])))
    @test check_invariants(r_cb)

    # 3D PairPotentialInteraction (ShiftedForce AzizPotential)
    U_p = PairPotentialInteraction(AzizPotential(); rmax = 3.5, ngrid = 32, nangle = 12, nsquare = 6, cutoff = CutoffMode.ShiftedForce)
    s_pcb = System(NoPotential(), U_p; N = 6, M = 8, β = 0.25, L = 16.0, dim = 3, λ = 6.0596, seed = 702, cache_pairs = false)
    s_prf = System(NoPotential(), U_p; N = 6, M = 8, β = 0.25, L = 16.0, dim = 3, λ = 6.0596, seed = 802, cache_pairs = false)
    r_pcb = Replicas(s_pcb, (Displace(0.5), Reshape(3)); count = 8, executor = ex)
    r_prf = Replicas(s_prf, (Displace(0.5), Reshape(3)); count = 8, executor = ref_ex)
    thermalise!(r_pcb; steps = 150, executor = ex)
    thermalise!(r_prf; steps = 3_000, executor = ref_ex)
    o_pcb = (ThermodynamicEnergy(s_pcb), CentroidVirialEnergy(s_pcb))
    o_prf = (ThermodynamicEnergy(s_prf), CentroidVirialEnergy(s_prf))
    measure!(r_pcb, o_pcb; steps = 500, every = 2, executor = ex)
    measure!(r_prf, o_prf; steps = 12_000, every = 16, executor = ref_ex)
    epc_cb, epc_rf = estimate(o_pcb[2]), estimate(o_prf[2])
    ept_cb = estimate(o_pcb[1])
    @test isfinite(epc_cb.mean)
    @test abs(epc_cb.mean - epc_rf.mean) < 4 * hypot(max(epc_cb.error, replica_error(o_pcb[2])), max(epc_rf.error, replica_error(o_prf[2])))
    @test abs(epc_cb.mean - ept_cb.mean) < 4 * hypot(max(epc_cb.error, replica_error(o_pcb[2])), max(ept_cb.error, replica_error(o_pcb[1])))
    @test check_invariants(r_pcb)
end

@testset "CheckerboardEx(HostLoop()) ScaledInteraction(PrimitivePairInteraction)" begin
    ex = CheckerboardEx(HostLoop(); ncells = 4, worldline_sweeps = 1)
    ref_ex = ThreadedEx()
    U_sc = ScaledInteraction(PrimitivePairInteraction(AzizPotential(); rmax = 4.5, cutoff = CutoffMode.ShiftedForce), 0.5)
    s_cb = System(NoPotential(), U_sc; N = 8, M = 6, β = 0.25, L = 19.0, dim = 3, λ = 6.0596, seed = 703, cache_pairs = false)
    s_rf = System(NoPotential(), U_sc; N = 8, M = 6, β = 0.25, L = 19.0, dim = 3, λ = 6.0596, seed = 803, cache_pairs = false)
    r_cb = Replicas(s_cb, (Displace(0.5), Reshape(2)); count = 8, executor = ex)
    r_rf = Replicas(s_rf, (Displace(0.5), Reshape(2)); count = 8, executor = ref_ex)
    thermalise!(r_cb; steps = 150, executor = ex)
    thermalise!(r_rf; steps = 3_000, executor = ref_ex)
    o_cb = (ThermodynamicEnergy(s_cb), CentroidVirialEnergy(s_cb))
    o_rf = (ThermodynamicEnergy(s_rf), CentroidVirialEnergy(s_rf))
    measure!(r_cb, o_cb; steps = 500, every = 2, executor = ex)
    measure!(r_rf, o_rf; steps = 12_000, every = 16, executor = ref_ex)
    et_cb, et_rf = estimate(o_cb[1]), estimate(o_rf[1])
    ec_cb = estimate(o_cb[2])
    @test abs(et_cb.mean - et_rf.mean) < 4 * hypot(max(et_cb.error, replica_error(o_cb[1])), max(et_rf.error, replica_error(o_rf[1])))
    @test abs(et_cb.mean - ec_cb.mean) < 4 * hypot(max(et_cb.error, replica_error(o_cb[1])), max(ec_cb.error, replica_error(o_cb[2])))
    @test check_invariants(r_cb)
end
