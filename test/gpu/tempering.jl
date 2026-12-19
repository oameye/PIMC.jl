# GPU-resident batched non-reversible parallel tempering (DEO, ADR 0092): exact finite-M
# energies at every temperature of a 4-temperature ladder, KernelAbstractions CPU (PoCL/SPIR-V)
# agreement with HostLoop, positive swap rates and round trips, configuration invariants across
# Primitive and TakahashiImada actions, and boundary ArgumentError checks.
using PathIntegralMonteCarlo, Test, Adapt, KernelAbstractions
using PathIntegralMonteCarlo: ChainFirst, ChainLast, HostLoop, chain, nchains, check_invariants
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))

@testset "4-temperature harmonic-pair ladder matches exact finite-M energies" begin
    M = 10
    κ = 2.0
    betas = [0.6, 0.9, 1.3, 1.8]
    L = 16
    s = System(HarmonicTrap(1.0), HarmonicInteraction(κ); N = 2, M, β = 1.0, L = 16.0, seed = 41, initial_extent = 2.0)
    moves = (Displace(1.0), Reshape(5), Permute(5))
    ex = KernelEx(HostLoop(); layout = ChainFirst())
    tb = TemperingBatch(s, moves, betas; ladders = L)
    @test length(tb) == L * length(betas)
    @test nchains(tb) == L * length(betas)

    thermalise!(tb; steps = 5_000, swap_every = 20, executor = ex)
    obs = [(ThermodynamicEnergy(s), VirialEnergy(s)) for _ in eachindex(betas)]
    measure!(tb, obs; steps = 20_000, every = 10, swap_every = 20, executor = ex)

    rates = swap_rates(tb)
    @test length(rates) == length(betas) - 1
    @test all(r -> 0.05 < r < 1.0, rates)
    @test round_trips(tb) > 0

    for (k, β) in enumerate(betas)
        exact = exact_energy_2(β, M, 2; κ, bosons = true)
        e_th = estimate(obs[k][1])
        e_vi = estimate(obs[k][2])
        @test sample_count(obs[k][1]) == L * 2_000
        @test abs(e_th.mean - exact) < 4 * max(e_th.error, replica_error(obs[k][1]))
        @test abs(e_vi.mean - exact) < 4 * max(e_vi.error, replica_error(obs[k][2]))
    end

    for c in 1:nchains(tb)
        @test check_invariants(chain(tb, c))
    end
end

@testset "KernelAbstractions CPU matches HostLoop and NamedTuple observables" begin
    betas = [0.7, 1.0, 1.4, 1.9]
    s = System(HarmonicTrap(1.0), HarmonicInteraction(1.5); N = 2, M = 8, β = 1.0, L = 16.0, seed = 42, initial_extent = 2.0)
    moves = (Displace(1.0), Reshape(4), Permute(4))
    host_ex = KernelEx(HostLoop(); layout = ChainFirst())
    ka_ex = KernelEx(KernelAbstractions.CPU(); layout = ChainFirst())

    tb_host = TemperingBatch(s, moves, betas; ladders = 4)
    tb_ka = TemperingBatch(s, moves, betas; ladders = 4)
    thermalise!(tb_host; steps = 300, swap_every = 15, executor = host_ex)
    thermalise!(tb_ka; steps = 300, swap_every = 15, executor = ka_ex)

    obs_host = [(energy = ThermodynamicEnergy(s), virial = VirialEnergy(s)) for _ in eachindex(betas)]
    obs_ka = [(energy = ThermodynamicEnergy(s), virial = VirialEnergy(s)) for _ in eachindex(betas)]
    measure!(tb_host, obs_host; steps = 600, every = 10, swap_every = 15, executor = host_ex)
    measure!(tb_ka, obs_ka; steps = 600, every = 10, swap_every = 15, executor = ka_ex)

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

@testset "TakahashiImada invariants (coupled and uncoupled forces)" begin
    betas = [0.8, 1.2, 1.6]
    ex = KernelEx(HostLoop(); layout = ChainFirst())
    for U in (NoInteraction(), HarmonicInteraction(0.5))
        s = System(HarmonicTrap(1.0), U; N = 2, M = 8, β = 1.0, L = 16.0, action = TakahashiImada(), seed = 43, initial_extent = 2.0)
        moves = canonical_moves(s)
        tb = TemperingBatch(s, moves, betas; ladders = 2)
        thermalise!(tb; steps = 200, swap_every = 10, executor = ex)
        obs = [(ThermodynamicEnergy(s),) for _ in eachindex(betas)]
        measure!(tb, obs; steps = 200, every = 10, swap_every = 10, executor = ex)
        for c in 1:nchains(tb)
            @test check_invariants(chain(tb, c))
        end
    end
end

struct UnknownTemperingObservable end

@testset "boundary ArgumentError checks" begin
    s = System(HarmonicTrap(1.0), HarmonicInteraction(1.0); N = 2, M = 8, β = 1.0, L = 16.0, seed = 44, initial_extent = 2.0)
    moves = canonical_moves(s)
    ex = KernelEx(HostLoop())

    # fewer than 2 temperatures
    @test_throws ArgumentError TemperingBatch(s, moves, Float64[])
    @test_throws ArgumentError TemperingBatch(s, moves, [1.0])
    # non-positive or non-finite betas
    @test_throws ArgumentError TemperingBatch(s, moves, [0.0, 1.0])
    @test_throws ArgumentError TemperingBatch(s, moves, [-0.5, 1.0])
    @test_throws ArgumentError TemperingBatch(s, moves, [1.0, Inf])
    # ladders < 1
    @test_throws ArgumentError TemperingBatch(s, moves, [0.5, 1.0]; ladders = 0)
    @test_throws ArgumentError TemperingBatch(s, moves, [0.5, 1.0]; ladders = -2)
    # non-canonical ensemble
    g = System(HarmonicTrap(1.0); N = 1, M = 8, β = 1.0, L = 16.0, ensemble = GrandCanonical(0.0; capacity = 3), seed = 45)
    @test_throws ArgumentError TemperingBatch(g, (Displace(1.0),), [0.5, 1.0])
    # unsupported (worm) moves
    @test_throws ArgumentError TemperingBatch(s, (Displace(1.0), OpenClose(4)), [0.5, 1.0])
    # Chin action is supported
    s_chin = System(HarmonicTrap(1.0), HarmonicInteraction(1.0); N = 2, M = 6, β = 0.8, L = 16.0, action = Chin(), seed = 47)
    tb_chin = TemperingBatch(s_chin, canonical_moves(s_chin), [0.8, 1.2])
    thermalise!(tb_chin; steps = 20, swap_every = 5, executor = ex)
    @test all(c -> check_invariants(chain(tb_chin, c)), 1:nchains(tb_chin))
    # tabulated propagator tied to a single τ
    sc = System(NoPotential(), ContactInteraction(0.5; rmax = 1.0, ngrid = 16); N = 2, M = 6, β = 1.0, L = 4.0, seed = 46)
    @test_throws ArgumentError TemperingBatch(sc, canonical_moves(sc), [0.8, 1.2])

    # invalid thermalise! / measure! arguments and unsupported executors
    tb = TemperingBatch(s, moves, [0.8, 1.2]; ladders = 2)
    @test_throws ArgumentError thermalise!(tb; steps = -1, executor = ex)
    @test_throws ArgumentError thermalise!(tb; steps = 10, swap_every = 0, executor = ex)
    for bad_ex in (SerialEx(), ThreadedEx(), KernelEx(HostLoop(), identity, [1, 2]))
        @test_throws ArgumentError thermalise!(tb; steps = 10, executor = bad_ex)
        @test_throws ArgumentError measure!(tb, [(ThermodynamicEnergy(s),), (ThermodynamicEnergy(s),)]; steps = 10, executor = bad_ex)
    end
    @test_throws ArgumentError measure!(tb, [(ThermodynamicEnergy(s),)]; steps = 10, executor = ex)
    @test_throws ArgumentError measure!(tb, [(UnknownTemperingObservable(),), (UnknownTemperingObservable(),)]; steps = 10, executor = ex)
    @test_throws ArgumentError measure!(tb, [(DensityITCF(chain(tb, 1)),), (DensityITCF(chain(tb, 2)),)]; steps = 10, executor = ex)
    @test_throws ArgumentError measure!(tb, [(ThermodynamicEnergy(s),), (ThermodynamicEnergy(s),)]; steps = 10, every = 0, executor = ex)
    @test_throws ArgumentError measure!(tb, [(ThermodynamicEnergy(s),), (ThermodynamicEnergy(s),)]; steps = 10, swap_every = 0, executor = ex)
end

@testset "CellList invariants preserved after swaps" begin
    s = System(NoPotential(), HardRodInteraction(0.1); N = 8, M = 4, β = 0.5, L = 16.0, dim = 1, seed = 48)
    moves = (Displace(0.5), Reshape(2))
    ex = KernelEx(HostLoop())
    tb = TemperingBatch(s, moves, [0.4, 0.6, 0.9]; ladders = 2)
    thermalise!(tb; steps = 200, swap_every = 10, executor = ex)
    for c in 1:nchains(tb)
        @test check_invariants(chain(tb, c))
    end
    @test all(>(0.0), swap_rates(tb))
end
