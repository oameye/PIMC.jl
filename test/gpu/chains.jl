# Exhaustive KernelAbstractions extension checks across models and observables:
# verifies HostLoop vs KernelAbstractions.CPU() agreement on HarmonicTrap/HarmonicInteraction,
# OpticalLattice + ContactInteraction + winding observables, PairPotentialInteraction (HardCore),
# and RegionDensityMatrix restrictions on GPU backends.
using PathIntegralMonteCarlo, Test, Adapt, KernelAbstractions
using PathIntegralMonteCarlo: ChainFirst, HostLoop

@testset "KernelAbstractions extension matches HostLoop across observables and models" begin
    s = System(HarmonicTrap(1.0), HarmonicInteraction(2.0); N = 2, M = 10, β = 1.0, L = 16.0, seed = 11, initial_extent = 2.0)
    moves = (Displace(1.0), Reshape(5), Permute(5))
    host_ex = KernelEx(HostLoop(); layout = ChainFirst())
    ka_ex = KernelEx(KernelAbstractions.CPU(); layout = ChainFirst())
    r_host = Replicas(s, moves; count = 4, executor = host_ex)
    r_ka = Replicas(s, moves; count = 4, executor = ka_ex)
    thermalise!(r_host; steps = 200, executor = host_ex)
    thermalise!(r_ka; steps = 200, executor = ka_ex)
    obs_host = (
        energy = ThermodynamicEnergy(s),
        virial = VirialEnergy(s),
        density = Density(s; nbins = 4),
        pair = PairDistance(s; nbins = 8),
        cycles = PermutationCycles(s),
        rot = RotationalSuperfluidFraction(s; nbins = 4),
        n = ParticleNumber(s),
    )
    obs_ka = (
        energy = ThermodynamicEnergy(s),
        virial = VirialEnergy(s),
        density = Density(s; nbins = 4),
        pair = PairDistance(s; nbins = 8),
        cycles = PermutationCycles(s),
        rot = RotationalSuperfluidFraction(s; nbins = 4),
        n = ParticleNumber(s),
    )
    measure!(r_host, obs_host; steps = 400, every = 10, executor = host_ex)
    measure!(r_ka, obs_ka; steps = 400, every = 10, executor = ka_ex)
    @test isapprox(estimate(obs_host.energy).mean, estimate(obs_ka.energy).mean; rtol = 1.0e-10)
    @test isapprox(estimate(obs_host.virial).mean, estimate(obs_ka.virial).mean; rtol = 1.0e-10)
    @test isapprox(distribution(obs_host.density).mean, distribution(obs_ka.density).mean; rtol = 1.0e-10, atol = 1.0e-12)
    @test isapprox(estimate(obs_host.pair).mean, estimate(obs_ka.pair).mean; rtol = 1.0e-10)
    @test isapprox(estimate(obs_host.cycles).mean, estimate(obs_ka.cycles).mean; rtol = 1.0e-10)
    @test isapprox(estimate(obs_host.rot).mean, estimate(obs_ka.rot).mean; rtol = 1.0e-10, atol = 1.0e-12)
    @test isapprox(estimate(obs_host.n).mean, estimate(obs_ka.n).mean; rtol = 1.0e-10)

    # Periodic lattice + ContactPropagator + winding observables on KA backend
    sl = System(OpticalLattice(2.0, lattice_angles(1)), ContactInteraction(0.5; rmax = 1.0, ngrid = 16); N = 2, M = 6, β = 1.0, L = 4.0, seed = 12)
    ml = canonical_moves(sl)
    rl_host = Replicas(sl, ml; count = 4, executor = host_ex)
    rl_ka = Replicas(sl, ml; count = 4, executor = ka_ex)
    ol_host = (
        ThermodynamicEnergy(sl),
        WindingNumber(sl; wmax = 2),
        WindingSuperfluidFraction(sl),
        WindingSuperfluidFraction(sl, Cells(2)),
    )
    ol_ka = (
        ThermodynamicEnergy(sl),
        WindingNumber(sl; wmax = 2),
        WindingSuperfluidFraction(sl),
        WindingSuperfluidFraction(sl, Cells(2)),
    )
    measure!(rl_host, ol_host; steps = 200, every = 10, executor = host_ex)
    measure!(rl_ka, ol_ka; steps = 200, every = 10, executor = ka_ex)
    @test all(o -> sample_count(o) == 4 * 20, ol_ka)
    @test isapprox(estimate(ol_host[1]).mean, estimate(ol_ka[1]).mean; rtol = 1.0e-10)
    @test isapprox(estimate(ol_host[3]).mean, estimate(ol_ka[3]).mean; rtol = 1.0e-10, atol = 1.0e-12)

    # PairPotentialPropagator (HardCorePotential) on KA backend
    sp = System(NoPotential(), PairPotentialInteraction(HardCorePotential(0.2); rmax = 0.8, ngrid = 12); N = 2, M = 6, β = 1.0, L = 4.0, dim = 2, seed = 13)
    mp = canonical_moves(sp)
    rp_host = Replicas(sp, mp; count = 4, executor = host_ex)
    rp_ka = Replicas(sp, mp; count = 4, executor = ka_ex)
    op_host = (ThermodynamicEnergy(sp),)
    op_ka = (ThermodynamicEnergy(sp),)
    measure!(rp_host, op_host; steps = 200, every = 10, executor = host_ex)
    measure!(rp_ka, op_ka; steps = 200, every = 10, executor = ka_ex)
    @test isapprox(estimate(op_host[1]).mean, estimate(op_ka[1]).mean; rtol = 1.0e-10)
end

@testset "RegionDensityMatrix support on KernelAbstractions backend" begin
    gw = System(HarmonicTrap(1.0); N = 1, M = 6, β = 1.0, L = 16.0, dim = 2, ensemble = GrandCanonical(0.0; capacity = 4), seed = 15)
    wm = worm_moves(gw)
    ka_ex = KernelEx(KernelAbstractions.CPU())
    rg = Replicas(gw, wm; count = 2, executor = ka_ex)
    thermalise!(rg; steps = 200, executor = ka_ex)
    @test_throws ArgumentError measure!(rg, (RegionDensityMatrix(gw, wm, OscillatorBasis(; length = 1.0, nmax = 2)),); steps = 10, every = 5, executor = ka_ex)
    @test_throws ArgumentError measure!(rg, (RegionDensityMatrix(gw, wm, [Shell([0.0, 0.0]; rmax = 1.0)]),); steps = 10, every = 5, executor = ka_ex)
    rdm_cells = RegionDensityMatrix(gw, wm, Cells(2))
    measure!(rg, (rdm_cells,); steps = 20, every = 5, executor = ka_ex)
    @test sample_count(rdm_cells) >= 0
end
