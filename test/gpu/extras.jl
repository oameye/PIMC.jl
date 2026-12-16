# Exhaustive KernelAbstractions.CPU() parity tests for auxiliary features:
# TabulatedPairPotential (KernelEx + CheckerboardEx), DensityITCF (KernelEx),
# PopulationAnnealing (anneal!), and windowed CentroidVirialEnergy.
# Run via `make test-gpu` or `PIMC_GPU_TESTS=1`.
using PathIntegralMonteCarlo, Test, Adapt, KernelAbstractions
using PathIntegralMonteCarlo: ChainLast, HostLoop, check_invariants, pair_potential

@testset "TabulatedPairPotential on KernelEx(CPU()) and CheckerboardEx(CPU())" begin
    aziz = AzizPotential()
    r_tab = collect(range(0.0, 6.0; length = 401))
    V_tab = TabulatedPairPotential(r_tab, [pair_potential(aziz, r) for r in r_tab])
    U_tab = PrimitivePairInteraction(V_tab; rmax = 4.0, cutoff = CutoffMode.ShiftedForce)

    host_ex = KernelEx(HostLoop(); layout = ChainLast())
    ka_ex = KernelEx(KernelAbstractions.CPU(); layout = ChainLast(), lanes_per_chain = 1)
    s_h = System(NoPotential(), U_tab; dim = 3, N = 4, M = 6, β = 0.2, L = 9.0, λ = 6.0596, seed = 801)
    s_k = System(NoPotential(), U_tab; dim = 3, N = 4, M = 6, β = 0.2, L = 9.0, λ = 6.0596, seed = 801)
    moves = (Displace(0.8), Reshape(3), Permute(3))
    r_h = Replicas(s_h, moves; count = 2, executor = host_ex)
    r_k = Replicas(s_k, moves; count = 2, executor = ka_ex)
    thermalise!(r_h; steps = 50, executor = host_ex)
    thermalise!(r_k; steps = 50, executor = ka_ex)
    o_h = (ThermodynamicEnergy(s_h), CentroidVirialEnergy(s_h))
    o_k = (ThermodynamicEnergy(s_k), CentroidVirialEnergy(s_k))
    measure!(r_h, o_h; steps = 100, every = 5, executor = host_ex)
    measure!(r_k, o_k; steps = 100, every = 5, executor = ka_ex)
    @test first(estimate(o_h[1])) ≈ first(estimate(o_k[1])) rtol = 1.0e-12
    @test first(estimate(o_h[2])) ≈ first(estimate(o_k[2])) rtol = 1.0e-12

    cb_ex = CheckerboardEx(KernelAbstractions.CPU())
    s_cb = System(NoPotential(), U_tab; dim = 3, N = 6, M = 6, β = 0.2, L = 17.0, λ = 6.0596, seed = 802)
    r_cb = Replicas(s_cb, (Displace(0.8), Reshape(3)); count = 1, executor = cb_ex)
    thermalise!(r_cb; steps = 20, executor = cb_ex)
    o_cb = (ThermodynamicEnergy(s_cb), CentroidVirialEnergy(s_cb))
    measure!(r_cb, o_cb; steps = 40, every = 5, executor = cb_ex)
    @test isfinite(first(estimate(o_cb[1])))
    @test isfinite(first(estimate(o_cb[2])))
    @test check_invariants(r_cb)
end

@testset "DensityITCF on 2D ContactInteraction: HostLoop vs KernelEx(CPU())" begin
    d, N, M, β, L, λ = 2, 4, 6, 1.0, 4.0, 0.5
    U = ContactInteraction(1.0; rmax = 1.5, ngrid = 32)
    R = 8

    s_h0 = System(NoPotential(), U; N, M, β, L, λ, dim = d, seed = 4001)
    r_h0 = Replicas(s_h0, (Displace(0.6), Reshape(3), Permute(3)); count = R)
    F_h0 = DensityITCF(s_h0; nmax = 1)
    measure!(r_h0, (F_h0,); steps = 500, every = 10, executor = KernelEx(HostLoop()))

    s_k0 = System(NoPotential(), U; N, M, β, L, λ, dim = d, seed = 4001)
    r_k0 = Replicas(s_k0, (Displace(0.6), Reshape(3), Permute(3)); count = R)
    F_k0 = DensityITCF(s_k0; nmax = 1)
    measure!(r_k0, (F_k0,); steps = 500, every = 10, executor = KernelEx(KernelAbstractions.CPU()))

    @test sample_count(F_h0) == sample_count(F_k0)
    @test distribution(F_h0).mean ≈ distribution(F_k0).mean rtol = 1.0e-12
    @test distribution(F_h0).error ≈ distribution(F_k0).error rtol = 1.0e-12

    s_host = System(NoPotential(), U; N, M, β, L, λ, dim = d, seed = 4002)
    r_host = Replicas(s_host, (Displace(0.6), Reshape(3), Permute(3)); count = R)
    thermalise!(r_host; steps = 2_000, executor = KernelEx(HostLoop()))
    F_host = DensityITCF(s_host; nmax = 1)
    measure!(r_host, (F_host,); steps = 10_000, every = 10, executor = KernelEx(HostLoop()))

    s_kern = System(NoPotential(), U; N, M, β, L, λ, dim = d, seed = 4002)
    r_kern = Replicas(s_kern, (Displace(0.6), Reshape(3), Permute(3)); count = R)
    thermalise!(r_kern; steps = 2_000, executor = KernelEx(KernelAbstractions.CPU()))
    F_kern = DensityITCF(s_kern; nmax = 1)
    measure!(r_kern, (F_kern,); steps = 10_000, every = 10, executor = KernelEx(KernelAbstractions.CPU()))

    d_host = distribution(F_host)
    d_kern = distribution(F_kern)
    @test sample_count(F_host) == sample_count(F_kern)
    @test all(≈(Float64(N); atol = 1.0e-12), d_kern.mean[1, :])
    max_z = maximum(
        abs(d_host.mean[i, j] - d_kern.mean[i, j]) / hypot(d_host.error[i, j], d_kern.error[i, j])
            for i in 2:size(d_host.mean, 1), j in axes(d_host.mean, 2)
    )
    @test max_z < 3.5
end

@testset "PopulationAnnealing: KernelEx(CPU()) matches KernelEx(HostLoop())" begin
    M, d, κ = 8, 2, 1.0
    β0, βf = 0.5, 1.5
    schedule = collect(range(β0, βf; length = 6))
    s = System(
        HarmonicTrap(1.0), HarmonicInteraction(κ);
        N = 2, M, β = β0, L = 20.0, dim = d, seed = 401, initial_extent = 2.0,
    )
    moves = (Displace(1.0), Reshape(4), Permute(4))
    host_ex = KernelEx(HostLoop())
    ka_ex = KernelEx(KernelAbstractions.CPU())

    r_host = Replicas(s, moves; count = 32, executor = host_ex)
    r_ka = Replicas(s, moves; count = 32, executor = ka_ex)
    res_host = anneal!(r_host, schedule; steps_per_stage = 100, thermalise_initial = 200, executor = host_ex)
    res_ka = anneal!(r_ka, schedule; steps_per_stage = 100, thermalise_initial = 200, executor = ka_ex)

    @test check_invariants(r_host)
    @test check_invariants(r_ka)
    @test isapprox(res_host.log_Z_ratio, res_ka.log_Z_ratio; rtol = 1.0e-10)
    @test isapprox(res_host.free_energy_diff, res_ka.free_energy_diff; rtol = 1.0e-10)
    @test isapprox(res_host.stage_log_Q, res_ka.stage_log_Q; rtol = 1.0e-10)
    @test res_host.entropic_family_size == res_ka.entropic_family_size
    @test res_host.mean_square_family_size == res_ka.mean_square_family_size
end

@testset "Windowed CentroidVirialEnergy: KernelEx(CPU()) matches HostLoop" begin
    s1 = System(HarmonicTrap(1.0), HarmonicInteraction(1.5); N = 3, M = 8, β = 1.5, L = 16.0, dim = 2, λ = 0.5, seed = 31)
    r1 = Replicas(s1, canonical_moves(s1); count = 4)
    o1 = (CentroidVirialEnergy(s1; window = 3),)
    thermalise!(r1; steps = 2_000, executor = KernelEx(HostLoop()))
    measure!(r1, o1; steps = 10_000, every = 10, executor = KernelEx(HostLoop()))

    s2 = System(HarmonicTrap(1.0), HarmonicInteraction(1.5); N = 3, M = 8, β = 1.5, L = 16.0, dim = 2, λ = 0.5, seed = 31)
    r2 = Replicas(s2, canonical_moves(s2); count = 4)
    o2 = (CentroidVirialEnergy(s2; window = 3),)
    thermalise!(r2; steps = 2_000, executor = KernelEx(KernelAbstractions.CPU()))
    measure!(r2, o2; steps = 10_000, every = 10, executor = KernelEx(KernelAbstractions.CPU()))

    @test estimate(o1[1]).mean ≈ estimate(o2[1]).mean rtol = 1.0e-12
    @test estimate(o1[1]).error ≈ estimate(o2[1]).error rtol = 1.0e-12
end

@testset "ParameterDerivative and FreeEnergyDerivative: KernelEx(CPU()) matches HostLoop" begin
    s = System(HarmonicTrap(1.0), HarmonicInteraction(1.5); N = 2, M = 8, β = 1.0, L = 16.0, seed = 420, initial_extent = 2.0)
    moves = canonical_moves(s)
    r_host = Replicas(s, moves; count = 4, executor = KernelEx(HostLoop()))
    r_cpu = Replicas(s, moves; count = 4, executor = KernelEx(KernelAbstractions.CPU()))
    thermalise!(r_host; steps = 2_000, executor = KernelEx(HostLoop()))
    thermalise!(r_cpu; steps = 2_000, executor = KernelEx(KernelAbstractions.CPU()))
    obs_host = (
        FreeEnergyDerivative(s; parameter = Parameter.Interaction),
        ParameterDerivative(s, VirialEnergy(s); parameter = Parameter.Interaction),
        ParameterDerivative(s, CentroidVirialEnergy(s; window = 3); parameter = Parameter.Potential),
    )
    obs_cpu = (
        FreeEnergyDerivative(s; parameter = Parameter.Interaction),
        ParameterDerivative(s, VirialEnergy(s); parameter = Parameter.Interaction),
        ParameterDerivative(s, CentroidVirialEnergy(s; window = 3); parameter = Parameter.Potential),
    )
    measure!(r_host, obs_host; steps = 8_000, every = 10, executor = KernelEx(HostLoop()))
    measure!(r_cpu, obs_cpu; steps = 8_000, every = 10, executor = KernelEx(KernelAbstractions.CPU()))
    for i in 1:3
        @test isapprox(estimate(obs_host[i]).mean, estimate(obs_cpu[i]).mean; rtol = 1.0e-12)
        @test isapprox(estimate(obs_host[i]).error, estimate(obs_cpu[i]).error; rtol = 1.0e-12)
        @test sample_count(obs_host[i]) == sample_count(obs_cpu[i]) == 3_200
    end
end
