# GPU CentroidVirialEnergy and PairCorrelation g(r) on KernelEx:
# verifies exact numerical agreement (HostLoop vs 1t vs W-lane) across periodic OpticalLattice,
# 2D harmonic + interaction (Primitive & TakahashiImada, Canonical & GrandCanonical worm),
# 2D ContactInteraction + CellList, 3D bulk He-4 (AzizPotential, CutoffMode.ShiftedForce,
# CellList), and multi-tile g(r) binning.
using PathIntegralMonteCarlo, Test, Adapt, KernelAbstractions
using PathIntegralMonteCarlo: ChainLast, HostLoop, check_invariants
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))

@testset "CentroidVirialEnergy on KernelEx: HostLoop vs 1t vs W-lane" begin
    host_ex = KernelEx(HostLoop(); layout = ChainLast())
    ka1_ex = KernelEx(KernelAbstractions.CPU(); layout = ChainLast(), lanes_per_chain = 1)
    ka4_ex = KernelEx(KernelAbstractions.CPU(); layout = ChainLast(), lanes_per_chain = 4)

    # 1. Periodic 2D OpticalLattice (Primitive and TakahashiImada)
    for action in (Primitive(), TakahashiImada())
        V_lat = OpticalLattice(2.0, lattice_angles(1))
        s_h = System(V_lat; N = 4, M = 8, β = 1.0, L = 8.0, dim = 2, action, seed = 201, cache_pairs = false)
        s_1 = System(V_lat; N = 4, M = 8, β = 1.0, L = 8.0, dim = 2, action, seed = 201, cache_pairs = false)
        s_w = System(V_lat; N = 4, M = 8, β = 1.0, L = 8.0, dim = 2, action, seed = 201, cache_pairs = false)
        m_lat() = (Displace(0.8), Reshape(4), Permute(4))
        r_h = Replicas(s_h, m_lat(); count = 4, executor = host_ex)
        r_1 = Replicas(s_1, m_lat(); count = 4, executor = ka1_ex)
        r_w = Replicas(s_w, m_lat(); count = 4, executor = ka4_ex)
        thermalise!(r_h; steps = 200, executor = host_ex)
        thermalise!(r_1; steps = 200, executor = ka1_ex)
        thermalise!(r_w; steps = 200, executor = ka4_ex)
        o_h = (ThermodynamicEnergy(s_h), CentroidVirialEnergy(s_h))
        o_1 = (ThermodynamicEnergy(s_1), CentroidVirialEnergy(s_1))
        o_w = (ThermodynamicEnergy(s_w), CentroidVirialEnergy(s_w))
        measure!(r_h, o_h; steps = 200, every = 10, executor = host_ex)
        measure!(r_1, o_1; steps = 200, every = 10, executor = ka1_ex)
        measure!(r_w, o_w; steps = 200, every = 10, executor = ka4_ex)
        @test isapprox(estimate(o_h[2]).mean, estimate(o_1[2]).mean; rtol = 1.0e-12)
        @test isapprox(estimate(o_h[2]).mean, estimate(o_w[2]).mean; rtol = 1.0e-12)
        @test isapprox(estimate(o_1[2]).mean, estimate(o_w[2]).mean; rtol = 1.0e-12)
        action isa Primitive && @test check_invariants(r_w)
    end

    # 2. 2D HarmonicTrap + HarmonicInteraction (Canonical and GrandCanonical worm)
    for (ens, make_moves) in (
            (Canonical(), s -> (Displace(0.8), Reshape(4), Permute(4))),
            (GrandCanonical(1.2; capacity = 8), s -> worm_moves(s)),
        )
        s_h = System(HarmonicTrap(1.0), HarmonicInteraction(0.8); N = 4, M = 8, β = 1.0, L = 14.0, dim = 2, ensemble = ens, seed = 202, initial_extent = 1.5, cache_pairs = false)
        s_1 = System(HarmonicTrap(1.0), HarmonicInteraction(0.8); N = 4, M = 8, β = 1.0, L = 14.0, dim = 2, ensemble = ens, seed = 202, initial_extent = 1.5, cache_pairs = false)
        s_w = System(HarmonicTrap(1.0), HarmonicInteraction(0.8); N = 4, M = 8, β = 1.0, L = 14.0, dim = 2, ensemble = ens, seed = 202, initial_extent = 1.5, cache_pairs = false)
        r_h = Replicas(s_h, make_moves(s_h); count = 4, executor = host_ex)
        r_1 = Replicas(s_1, make_moves(s_1); count = 4, executor = ka1_ex)
        r_w = Replicas(s_w, make_moves(s_w); count = 4, executor = ka4_ex)
        thermalise!(r_h; steps = 300, executor = host_ex)
        thermalise!(r_1; steps = 300, executor = ka1_ex)
        thermalise!(r_w; steps = 300, executor = ka4_ex)
        o_h = (ThermodynamicEnergy(s_h), CentroidVirialEnergy(s_h))
        o_1 = (ThermodynamicEnergy(s_1), CentroidVirialEnergy(s_1))
        o_w = (ThermodynamicEnergy(s_w), CentroidVirialEnergy(s_w))
        measure!(r_h, o_h; steps = 200, every = 10, executor = host_ex)
        measure!(r_1, o_1; steps = 200, every = 10, executor = ka1_ex)
        measure!(r_w, o_w; steps = 200, every = 10, executor = ka4_ex)
        @test isapprox(estimate(o_h[2]).mean, estimate(o_1[2]).mean; rtol = 1.0e-12)
        @test isapprox(estimate(o_h[2]).mean, estimate(o_w[2]).mean; rtol = 1.0e-12)
        @test check_invariants(r_w)
    end

    # 3. 3D bulk He-4: AzizPotential + CutoffMode.ShiftedForce + CellList + worm moves (1t vs 4w)
    U_he = PrimitivePairInteraction(AzizPotential(); rmax = 4.0, cutoff = CutoffMode.ShiftedForce)
    s_he_h = System(NoPotential(), U_he; N = 12, M = 8, β = 0.5, L = 11.0, dim = 3, λ = 6.0596, seed = 203, cache_pairs = false)
    s_he_1 = System(NoPotential(), U_he; N = 12, M = 8, β = 0.5, L = 11.0, dim = 3, λ = 6.0596, seed = 203, cache_pairs = false)
    s_he_w = System(NoPotential(), U_he; N = 12, M = 8, β = 0.5, L = 11.0, dim = 3, λ = 6.0596, seed = 203, cache_pairs = false)
    m_he() = (Displace(0.4), Reshape(4), OpenClose(4; sector_weight = 3.0), AdvanceRecede(2), Swap(3))
    r_he_h = Replicas(s_he_h, m_he(); count = 4, executor = host_ex)
    r_he_1 = Replicas(s_he_1, m_he(); count = 4, executor = ka1_ex)
    r_he_w = Replicas(s_he_w, m_he(); count = 4, executor = ka4_ex)
    thermalise!(r_he_h; steps = 400, executor = host_ex)
    thermalise!(r_he_1; steps = 400, executor = ka1_ex)
    thermalise!(r_he_w; steps = 400, executor = ka4_ex)
    o_he_h = (ThermodynamicEnergy(s_he_h), CentroidVirialEnergy(s_he_h))
    o_he_1 = (ThermodynamicEnergy(s_he_1), CentroidVirialEnergy(s_he_1))
    o_he_w = (ThermodynamicEnergy(s_he_w), CentroidVirialEnergy(s_he_w))
    measure!(r_he_h, o_he_h; steps = 200, every = 10, executor = host_ex)
    measure!(r_he_1, o_he_1; steps = 200, every = 10, executor = ka1_ex)
    measure!(r_he_w, o_he_w; steps = 200, every = 10, executor = ka4_ex)
    @test isapprox(estimate(o_he_h[1]).mean, estimate(o_he_w[1]).mean; rtol = 1.0e-12)
    @test isapprox(estimate(o_he_h[2]).mean, estimate(o_he_1[2]).mean; rtol = 1.0e-12)
    @test isapprox(estimate(o_he_h[2]).mean, estimate(o_he_w[2]).mean; rtol = 1.0e-12)
    @test check_invariants(r_he_w)

    # 4. Exact finite-M agreement on 2D interacting bosons via workgroup CentroidVirialEnergy
    β, M, d, κ = 1.0, 10, 2, 1.5
    s_ex = System(HarmonicTrap(1.0), HarmonicInteraction(κ); N = 2, M, β, L = 16.0, dim = d, seed = 204, initial_extent = 2.0, cache_pairs = false)
    r_ex = Replicas(s_ex, (Displace(1.0), Reshape(5), Permute(5)); count = 16, executor = ka4_ex)
    thermalise!(r_ex; steps = 2_000, executor = ka4_ex)
    o_ex = (ThermodynamicEnergy(s_ex), CentroidVirialEnergy(s_ex))
    measure!(r_ex, o_ex; steps = 6_000, every = 10, executor = ka4_ex)
    exact = exact_energy_2(β, M, d; κ, bosons = true)
    ecv = estimate(o_ex[2])
    @test abs(ecv.mean - exact) < 4 * max(ecv.error, replica_error(o_ex[2]))
end

@testset "PairCorrelation g(r) on KernelEx: HostLoop vs 1t vs W-lane" begin
    host_ex = KernelEx(HostLoop(); layout = ChainLast())
    ka1_ex = KernelEx(KernelAbstractions.CPU(); layout = ChainLast(), lanes_per_chain = 1)
    ka4_ex = KernelEx(KernelAbstractions.CPU(); layout = ChainLast(), lanes_per_chain = 4)
    ka32_ex = KernelEx(KernelAbstractions.CPU(); layout = ChainLast(), lanes_per_chain = 32)

    # 1. 2D ContactInteraction + active CellList (Canonical and GrandCanonical worm)
    for (ens, make_moves, nbins, therm_steps, meas_steps) in (
            (Canonical(), s -> (Displace(0.8), Reshape(4), Permute(4)), 60, 100, 80),
            (GrandCanonical(0.5; capacity = 24), s -> worm_moves(s), 40, 60, 60),
        )
        s_h = System(NoPotential(), ContactInteraction(0.5; rmax = 1.2, ngrid = 16); N = 12, M = 8, β = 1.0, L = 14.0, dim = 2, ensemble = ens, seed = 205, cache_pairs = false)
        s_1 = System(NoPotential(), ContactInteraction(0.5; rmax = 1.2, ngrid = 16); N = 12, M = 8, β = 1.0, L = 14.0, dim = 2, ensemble = ens, seed = 205, cache_pairs = false)
        s_w = System(NoPotential(), ContactInteraction(0.5; rmax = 1.2, ngrid = 16); N = 12, M = 8, β = 1.0, L = 14.0, dim = 2, ensemble = ens, seed = 205, cache_pairs = false)
        r_h = Replicas(s_h, make_moves(s_h); count = 4, executor = host_ex)
        r_1 = Replicas(s_1, make_moves(s_1); count = 4, executor = ka1_ex)
        r_w = Replicas(s_w, make_moves(s_w); count = 4, executor = ka4_ex)
        thermalise!(r_h; steps = therm_steps, executor = host_ex)
        thermalise!(r_1; steps = therm_steps, executor = ka1_ex)
        thermalise!(r_w; steps = therm_steps, executor = ka4_ex)
        o_h = (PairCorrelation(s_h; nbins, rmax = 3.0),)
        o_1 = (PairCorrelation(s_1; nbins, rmax = 3.0),)
        o_w = (PairCorrelation(s_w; nbins, rmax = 3.0),)
        measure!(r_h, o_h; steps = meas_steps, every = 10, executor = host_ex)
        measure!(r_1, o_1; steps = meas_steps, every = 10, executor = ka1_ex)
        measure!(r_w, o_w; steps = meas_steps, every = 10, executor = ka4_ex)
        d_h, d_1, d_w = distribution(o_h[1]), distribution(o_1[1]), distribution(o_w[1])
        @test isapprox(d_h.mean, d_1.mean; rtol = 1.0e-12, atol = 1.0e-12)
        @test isapprox(d_h.mean, d_w.mean; rtol = 1.0e-12, atol = 1.0e-12)
        @test isapprox(d_h.error, d_w.error; rtol = 1.0e-12, atol = 1.0e-12)
        @test check_invariants(r_w)
    end

    # 2. 3D bulk He-4 (AzizPotential, ShiftedForce, CellList) + multi-tile nbins = 200 at W = 32
    U_he = PrimitivePairInteraction(AzizPotential(); rmax = 4.0, cutoff = CutoffMode.ShiftedForce)
    s_he_h = System(NoPotential(), U_he; N = 12, M = 8, β = 0.5, L = 11.0, dim = 3, λ = 6.0596, seed = 206, cache_pairs = false)
    s_he_1 = System(NoPotential(), U_he; N = 12, M = 8, β = 0.5, L = 11.0, dim = 3, λ = 6.0596, seed = 206, cache_pairs = false)
    s_he_w = System(NoPotential(), U_he; N = 12, M = 8, β = 0.5, L = 11.0, dim = 3, λ = 6.0596, seed = 206, cache_pairs = false)
    m_he() = (Displace(0.4), Reshape(4), Permute(4))
    r_he_h = Replicas(s_he_h, m_he(); count = 2, executor = host_ex)
    r_he_1 = Replicas(s_he_1, m_he(); count = 2, executor = ka1_ex)
    r_he_w = Replicas(s_he_w, m_he(); count = 2, executor = ka32_ex)
    o_he_h = (CentroidVirialEnergy(s_he_h), PairCorrelation(s_he_h; nbins = 200, rmax = 5.0))
    o_he_1 = (CentroidVirialEnergy(s_he_1), PairCorrelation(s_he_1; nbins = 200, rmax = 5.0))
    o_he_w = (CentroidVirialEnergy(s_he_w), PairCorrelation(s_he_w; nbins = 200, rmax = 5.0))
    measure!(r_he_h, o_he_h; steps = 30, every = 10, executor = host_ex)
    measure!(r_he_1, o_he_1; steps = 30, every = 10, executor = ka1_ex)
    measure!(r_he_w, o_he_w; steps = 30, every = 10, executor = ka32_ex)
    @test isapprox(estimate(o_he_h[1]).mean, estimate(o_he_w[1]).mean; rtol = 1.0e-12)
    d_h, d_1, d_w = distribution(o_he_h[2]), distribution(o_he_1[2]), distribution(o_he_w[2])
    @test isapprox(d_h.mean, d_1.mean; rtol = 1.0e-12, atol = 1.0e-12)
    @test isapprox(d_h.mean, d_w.mean; rtol = 1.0e-12, atol = 1.0e-12)
    @test check_invariants(r_he_w)

    # 3. TakahashiImada path for PairCorrelation on workgroup kernel
    s_ti_h = System(HarmonicTrap(1.0), HarmonicInteraction(0.5); N = 6, M = 6, β = 1.0, L = 14.0, dim = 2, action = TakahashiImada(), seed = 207, initial_extent = 1.5, cache_pairs = false)
    s_ti_w = System(HarmonicTrap(1.0), HarmonicInteraction(0.5); N = 6, M = 6, β = 1.0, L = 14.0, dim = 2, action = TakahashiImada(), seed = 207, initial_extent = 1.5, cache_pairs = false)
    r_ti_h = Replicas(s_ti_h, (Displace(0.8), Reshape(3)); count = 4, executor = host_ex)
    r_ti_w = Replicas(s_ti_w, (Displace(0.8), Reshape(3)); count = 4, executor = ka4_ex)
    thermalise!(r_ti_h; steps = 60, executor = host_ex)
    thermalise!(r_ti_w; steps = 60, executor = ka4_ex)
    o_ti_h = (PairCorrelation(s_ti_h; nbins = 30, rmax = 5.0),)
    o_ti_w = (PairCorrelation(s_ti_w; nbins = 30, rmax = 5.0),)
    measure!(r_ti_h, o_ti_h; steps = 60, every = 10, executor = host_ex)
    measure!(r_ti_w, o_ti_w; steps = 60, every = 10, executor = ka4_ex)
    @test isapprox(distribution(o_ti_h[1]).mean, distribution(o_ti_w[1]).mean; rtol = 1.0e-12, atol = 1.0e-12)
    @test check_invariants(r_ti_w)
end
