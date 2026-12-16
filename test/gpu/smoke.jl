# Compact smoke test for PIMCKernelAbstractionsExt on KernelAbstractions.CPU():
# exercises every fast 1-lane GPU extension entry point (canonical, GrandCanonical worm +
# RegionDensityMatrix, CheckerboardEx + DensityITCF, TemperingBatch, and anneal!) against
# HostLoop. Exhaustive multi-model and W > 1 workgroup-per-chain GPU tests live under
# test/gpu/ (`make test-gpu`).
using PathIntegralMonteCarlo, Test, Adapt, KernelAbstractions
using PathIntegralMonteCarlo: ChainLast, HostLoop, chain, nchains, check_invariants

@testset "KernelEx(CPU; lanes_per_chain = 1) canonical matches HostLoop" begin
    s = System(HarmonicTrap(1.0), HarmonicInteraction(1.5); N = 4, M = 8, β = 1.0, L = 16.0, seed = 11, initial_extent = 2.0)
    moves = (Displace(1.0), Reshape(4), Permute(4))
    host_ex = KernelEx(HostLoop(); layout = ChainLast())
    ka_ex = KernelEx(KernelAbstractions.CPU(); layout = ChainLast(), lanes_per_chain = 1)
    r_host = Replicas(s, moves; count = 4, executor = host_ex)
    r_ka = Replicas(s, moves; count = 4, executor = ka_ex)
    thermalise!(r_host; steps = 100, executor = host_ex)
    thermalise!(r_ka; steps = 100, executor = ka_ex)
    obs_host = (
        energy = ThermodynamicEnergy(s),
        virial = VirialEnergy(s),
        centroid = CentroidVirialEnergy(s),
        pair = PairDistance(s; nbins = 8),
        gr = PairCorrelation(s; nbins = 16, rmax = 4.0),
        cycles = PermutationCycles(s),
    )
    obs_ka = (
        energy = ThermodynamicEnergy(s),
        virial = VirialEnergy(s),
        centroid = CentroidVirialEnergy(s),
        pair = PairDistance(s; nbins = 8),
        gr = PairCorrelation(s; nbins = 16, rmax = 4.0),
        cycles = PermutationCycles(s),
    )
    measure!(r_host, obs_host; steps = 200, every = 10, executor = host_ex)
    measure!(r_ka, obs_ka; steps = 200, every = 10, executor = ka_ex)
    @test isapprox(estimate(obs_host.energy).mean, estimate(obs_ka.energy).mean; rtol = 1.0e-10)
    @test isapprox(estimate(obs_host.virial).mean, estimate(obs_ka.virial).mean; rtol = 1.0e-10)
    @test isapprox(estimate(obs_host.centroid).mean, estimate(obs_ka.centroid).mean; rtol = 1.0e-10)
    @test isapprox(estimate(obs_host.pair).mean, estimate(obs_ka.pair).mean; rtol = 1.0e-10)
    @test isapprox(distribution(obs_host.gr).mean, distribution(obs_ka.gr).mean; rtol = 1.0e-10, atol = 1.0e-12)
    @test isapprox(estimate(obs_host.cycles).mean, estimate(obs_ka.cycles).mean; rtol = 1.0e-10)
    @test check_invariants(r_ka)
end

@testset "KernelEx(CPU; lanes_per_chain = 1) GrandCanonical worm and RegionDensityMatrix" begin
    s = System(NoPotential(); N = 2, M = 6, β = 1.0, L = 6.0, dim = 2, ensemble = GrandCanonical(0.2; capacity = 6), seed = 15)
    moves = worm_moves(s)
    host_ex = KernelEx(HostLoop(); layout = ChainLast())
    ka_ex = KernelEx(KernelAbstractions.CPU(); layout = ChainLast(), lanes_per_chain = 1)
    r_host = Replicas(s, moves; count = 4, executor = host_ex)
    r_ka = Replicas(s, moves; count = 4, executor = ka_ex)
    thermalise!(r_host; steps = 500, executor = host_ex)
    thermalise!(r_ka; steps = 500, executor = ka_ex)
    obs_host = (
        energy = ThermodynamicEnergy(s),
        n = ParticleNumber(s),
        cf = CondensateFraction(s, moves),
        rdm = RegionDensityMatrix(s, moves, Cells(2)),
    )
    obs_ka = (
        energy = ThermodynamicEnergy(s),
        n = ParticleNumber(s),
        cf = CondensateFraction(s, moves),
        rdm = RegionDensityMatrix(s, moves, Cells(2)),
    )
    measure!(r_host, obs_host; steps = 200, every = 10, executor = host_ex)
    measure!(r_ka, obs_ka; steps = 200, every = 10, executor = ka_ex)
    @test isapprox(estimate(obs_host.energy).mean, estimate(obs_ka.energy).mean; rtol = 1.0e-10)
    @test isapprox(estimate(obs_host.n).mean, estimate(obs_ka.n).mean; rtol = 1.0e-10)
    @test isapprox(estimate(obs_host.cf).mean, estimate(obs_ka.cf).mean; rtol = 1.0e-10)
    @test sample_count(obs_ka.rdm) == sample_count(obs_host.rdm)
    @test check_invariants(r_ka)
    @test_throws ArgumentError measure!(r_ka, (RegionDensityMatrix(s, moves, OscillatorBasis(; length = 1.0, nmax = 2)),); steps = 10, every = 5, executor = ka_ex)
    @test_throws ArgumentError measure!(r_ka, (RegionDensityMatrix(s, moves, [Shell([0.0, 0.0]; rmax = 1.0)]),); steps = 10, every = 5, executor = ka_ex)
end

@testset "CheckerboardEx(CPU) matches HostLoop" begin
    host_ex = CheckerboardEx(HostLoop(); ncells = 4, worldline_sweeps = 1)
    ka_ex = CheckerboardEx(KernelAbstractions.CPU(); ncells = 4, worldline_sweeps = 1)
    U_c = ContactInteraction(0.5; rmax = 1.2, ngrid = 16)
    s_h = System(NoPotential(), U_c; N = 12, M = 6, β = 1.0, L = 10.0, dim = 2, seed = 101, cache_pairs = false)
    s_k = System(NoPotential(), U_c; N = 12, M = 6, β = 1.0, L = 10.0, dim = 2, seed = 101, cache_pairs = false)
    r_h = Replicas(s_h, (Displace(0.4), Reshape(2)); count = 2, executor = host_ex)
    r_k = Replicas(s_k, (Displace(0.4), Reshape(2)); count = 2, executor = ka_ex)
    thermalise!(r_h; steps = 10, executor = host_ex)
    thermalise!(r_k; steps = 10, executor = ka_ex)
    o_h = (ThermodynamicEnergy(s_h), PairCorrelation(s_h; rmax = 4.0, nbins = 16), DensityITCF(s_h; nmax = 1))
    o_k = (ThermodynamicEnergy(s_k), PairCorrelation(s_k; rmax = 4.0, nbins = 16), DensityITCF(s_k; nmax = 1))
    measure!(r_h, o_h; steps = 20, every = 2, executor = host_ex)
    measure!(r_k, o_k; steps = 20, every = 2, executor = ka_ex)
    @test isapprox(estimate(o_h[1]).mean, estimate(o_k[1]).mean; rtol = 1.0e-12)
    @test isapprox(distribution(o_h[2]).mean, distribution(o_k[2]).mean; rtol = 1.0e-12)
    @test isapprox(distribution(o_h[3]).mean, distribution(o_k[3]).mean; rtol = 1.0e-12)
    @test check_invariants(r_k)
end

@testset "TemperingBatch on KernelEx(CPU) matches HostLoop" begin
    betas = [0.7, 1.0, 1.4, 1.9]
    s = System(HarmonicTrap(1.0), HarmonicInteraction(1.5); N = 2, M = 8, β = 1.0, L = 16.0, seed = 42, initial_extent = 2.0)
    moves = (Displace(1.0), Reshape(4), Permute(4))
    host_ex = KernelEx(HostLoop(); layout = ChainLast())
    ka_ex = KernelEx(KernelAbstractions.CPU(); layout = ChainLast())
    tb_host = TemperingBatch(s, moves, betas; ladders = 4, executor = host_ex)
    tb_ka = TemperingBatch(s, moves, betas; ladders = 4, executor = ka_ex)
    thermalise!(tb_host; steps = 200, swap_every = 15, executor = host_ex)
    thermalise!(tb_ka; steps = 200, swap_every = 15, executor = ka_ex)
    obs_host = [(energy = ThermodynamicEnergy(s), virial = VirialEnergy(s)) for _ in eachindex(betas)]
    obs_ka = [(energy = ThermodynamicEnergy(s), virial = VirialEnergy(s)) for _ in eachindex(betas)]
    measure!(tb_host, obs_host; steps = 300, every = 10, swap_every = 15, executor = host_ex)
    measure!(tb_ka, obs_ka; steps = 300, every = 10, swap_every = 15, executor = ka_ex)
    @test swap_rates(tb_host) == swap_rates(tb_ka)
    @test round_trips(tb_host) == round_trips(tb_ka)
    for k in eachindex(betas)
        @test isapprox(estimate(obs_host[k].energy).mean, estimate(obs_ka[k].energy).mean; rtol = 1.0e-10)
        @test isapprox(estimate(obs_host[k].virial).mean, estimate(obs_ka[k].virial).mean; rtol = 1.0e-10)
    end
    for c in 1:nchains(tb_ka)
        @test check_invariants(chain(tb_ka, c))
    end
end

@testset "Population annealing (anneal!) on KernelEx(CPU) matches HostLoop" begin
    schedule = [0.6, 1.0, 1.4]
    s = System(HarmonicTrap(1.0), HarmonicInteraction(1.5); N = 2, M = 8, β = 0.6, L = 16.0, seed = 401, initial_extent = 2.0)
    moves = (Displace(1.0), Reshape(4), Permute(4))
    host_ex = KernelEx(HostLoop(); layout = ChainLast())
    ka_ex = KernelEx(KernelAbstractions.CPU(); layout = ChainLast())
    r_host = Replicas(s, moves; count = 8, executor = host_ex)
    r_ka = Replicas(s, moves; count = 8, executor = ka_ex)
    res_host = anneal!(r_host, schedule; steps_per_stage = 50, thermalise_initial = 100, executor = host_ex)
    res_ka = anneal!(r_ka, schedule; steps_per_stage = 50, thermalise_initial = 100, executor = ka_ex)
    @test isapprox(res_host.log_Z_ratio, res_ka.log_Z_ratio; rtol = 1.0e-10)
    @test res_host.entropic_family_size == res_ka.entropic_family_size
    @test check_invariants(r_ka)
end
