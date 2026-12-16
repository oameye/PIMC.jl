# Worm moves, GrandCanonical, and G-sector observables on KernelEx (HostLoop and KernelAbstractions.CPU):
# exact finite-M statistics, HostLoop vs KernelAbstractions.CPU agreement, sector-weight tuning,
# and invariant checks after write-back.
using PathIntegralMonteCarlo, Test, Adapt, KernelAbstractions
using PathIntegralMonteCarlo: ChainFirst, ChainLast, HostLoop, check_invariants
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))

@testset "Canonical worm on 2-boson trap: exact finite-M energy" begin
    β, M, d, κ = 1.0, 10, 2, 1.0
    s = System(HarmonicTrap(1.0), HarmonicInteraction(κ); N = 2, M, β, L = 16.0, dim = d, seed = 31, initial_extent = 2.0)
    moves = worm_moves(s)
    ex = KernelEx(HostLoop(); layout = ChainFirst())
    r = Replicas(s, moves; count = 32, executor = ex)
    thermalise!(r; steps = 20_000, executor = ex)
    obs = (
        energy = ThermodynamicEnergy(s),
        obdm = OneBodyDensityMatrix(s, moves; nbins = 12, rmax = 4.0, regrowths = 2),
    )
    measure!(r, obs; steps = 40_000, every = 10, executor = ex)
    exact = exact_energy_2(β, M, d; κ, bosons = true)
    e = estimate(obs.energy)
    @info "KernelEx canonical worm (2-boson trap)" exact e replica_error(obs.energy)
    @test agrees(e, exact)
    @test abs(e.mean - exact) < 4 * replica_error(obs.energy)
    @test check_invariants(r)
    d_obdm = distribution(obs.obdm)
    @test all(isfinite, d_obdm.mean) && any(>(0.0), d_obdm.mean)
end

@testset "Canonical worm on 2 ideal bosons on a torus: exact energy and CondensateFraction" begin
    β, M, L, λ, d, N = 2.0, 8, 4.0, 0.5, 2, 2
    s = System(NoPotential(); N, M, β, L, λ, dim = d, seed = 32)
    moves = worm_moves(s)
    ex = KernelEx(HostLoop(); layout = ChainFirst())
    r = Replicas(s, moves; count = 32, executor = ex)
    thermalise!(r; steps = 20_000, executor = ex)
    obs = (
        energy = ThermodynamicEnergy(s),
        cf = CondensateFraction(s, moves),
        gf = GreensFunction(s, moves; nmax = 1, regrowths = 2),
    )
    measure!(r, obs; steps = 40_000, every = 10, executor = ex)
    exact_E, _ = free_bosons(β, L, λ, d, N)
    Z = canonical_partition_functions(k -> free_cycle(k, β, L, λ).z^d, N)
    exact_cf = sum(Z[N - k + 1] for k in 1:N) / (N * Z[N + 1])
    e = estimate(obs.energy)
    cf = estimate(obs.cf)
    @info "KernelEx canonical worm (torus)" exact_E e exact_cf cf
    @test agrees(e, exact_E)
    @test agrees(cf, exact_cf)
    @test check_invariants(r)
    g = distribution(obs.gf)
    @test all(isfinite, g.mean) && g.mean[1, 1] > 0
end

@testset "Canonical worm: HostLoop matches KernelAbstractions.CPU" begin
    s = System(NoPotential(); N = 2, M = 6, β = 1.5, L = 4.0, dim = 2, seed = 33)
    moves = worm_moves(s)
    host_ex = KernelEx(HostLoop(); layout = ChainFirst())
    ka_ex = KernelEx(KernelAbstractions.CPU(); layout = ChainFirst())
    r_host = Replicas(s, moves; count = 4, executor = host_ex)
    r_ka = Replicas(s, moves; count = 4, executor = ka_ex)
    thermalise!(r_host; steps = 10_000, executor = host_ex)
    thermalise!(r_ka; steps = 10_000, executor = ka_ex)
    obs_host = (
        energy = ThermodynamicEnergy(s),
        cf = CondensateFraction(s, moves),
        obdm = OneBodyDensityMatrix(s, moves; nbins = 8, rmax = 2.0, regrowths = 2),
        gf = GreensFunction(s, moves; nmax = 1, regrowths = 2),
    )
    obs_ka = (
        energy = ThermodynamicEnergy(s),
        cf = CondensateFraction(s, moves),
        obdm = OneBodyDensityMatrix(s, moves; nbins = 8, rmax = 2.0, regrowths = 2),
        gf = GreensFunction(s, moves; nmax = 1, regrowths = 2),
    )
    measure!(r_host, obs_host; steps = 2_000, every = 10, executor = host_ex)
    measure!(r_ka, obs_ka; steps = 2_000, every = 10, executor = ka_ex)
    @test isapprox(estimate(obs_host.energy).mean, estimate(obs_ka.energy).mean; rtol = 1.0e-10)
    @test isapprox(estimate(obs_host.cf).mean, estimate(obs_ka.cf).mean; rtol = 1.0e-10)
    @test isapprox(distribution(obs_host.obdm).mean, distribution(obs_ka.obdm).mean; rtol = 1.0e-10, atol = 1.0e-12)
    @test isapprox(distribution(obs_host.gf).mean, distribution(obs_ka.gf).mean; rtol = 1.0e-10, atol = 1.0e-12)
    @test check_invariants(r_ka)
end

@testset "GrandCanonical on KernelEx: exact finite-M energy, N, compressibility, and OBDM" begin
    β, M, L, d, μ, cap = 1.0, 8, 12.0, 1, 0.8, 5
    s = System(HarmonicTrap(1.0); N = 2, M, β, L, dim = d, ensemble = GrandCanonical(μ; capacity = cap), seed = 34)
    moves = worm_moves(s)
    ex = KernelEx(HostLoop(); layout = ChainFirst())
    r = Replicas(s, moves; count = 32, executor = ex)
    thermalise!(r; steps = 20_000, executor = ex)
    obs = (
        energy = ThermodynamicEnergy(s),
        n = ParticleNumber(s),
        kappa = Compressibility(s),
        obdm = OneBodyDensityMatrix(s, moves; nbins = 10, rmax = 4.0, regrowths = 2),
    )
    measure!(r, obs; steps = 40_000, every = 10, executor = ex)
    τ = β / M
    Z, E_ladder = ideal_boson_ladder(
        k -> exp(d * mode_lnz(periodic(k * M), τ, 1.0)),
        k -> d * k * mode_energy(periodic(k * M), τ, 1.0, k * M),
        cap,
    )
    exact = grand_canonical_moments(Z, E_ladder, β, μ; V = L^d)
    e = estimate(obs.energy)
    n_est = estimate(obs.n)
    k_est = estimate(obs.kappa)
    @info "KernelEx GrandCanonical" exact e n_est k_est
    @test agrees(e, exact.energy)
    @test agrees(n_est, exact.N)
    @test agrees(k_est, exact.compressibility)
    @test check_invariants(r)
    d_obdm = distribution(obs.obdm)
    @test all(isfinite, d_obdm.mean) && any(>(0.0), d_obdm.mean)
end

@testset "GrandCanonical: HostLoop matches KernelAbstractions.CPU" begin
    β, M, L, d, μ, cap = 1.0, 8, 12.0, 1, 0.8, 5
    s = System(HarmonicTrap(1.0); N = 2, M, β, L, dim = d, ensemble = GrandCanonical(μ; capacity = cap), seed = 35)
    moves = worm_moves(s)
    host_ex = KernelEx(HostLoop(); layout = ChainFirst())
    ka_ex = KernelEx(KernelAbstractions.CPU(); layout = ChainFirst())
    r_host = Replicas(s, moves; count = 4, executor = host_ex)
    r_ka = Replicas(s, moves; count = 4, executor = ka_ex)
    thermalise!(r_host; steps = 10_000, executor = host_ex)
    thermalise!(r_ka; steps = 10_000, executor = ka_ex)
    obs_host = (
        energy = ThermodynamicEnergy(s),
        n = ParticleNumber(s),
        kappa = Compressibility(s),
        obdm = OneBodyDensityMatrix(s, moves; nbins = 8, rmax = 4.0, regrowths = 2),
    )
    obs_ka = (
        energy = ThermodynamicEnergy(s),
        n = ParticleNumber(s),
        kappa = Compressibility(s),
        obdm = OneBodyDensityMatrix(s, moves; nbins = 8, rmax = 4.0, regrowths = 2),
    )
    measure!(r_host, obs_host; steps = 2_000, every = 10, executor = host_ex)
    measure!(r_ka, obs_ka; steps = 2_000, every = 10, executor = ka_ex)
    @test isapprox(estimate(obs_host.energy).mean, estimate(obs_ka.energy).mean; rtol = 1.0e-10)
    @test isapprox(estimate(obs_host.n).mean, estimate(obs_ka.n).mean; rtol = 1.0e-10)
    @test isapprox(estimate(obs_host.kappa).mean, estimate(obs_ka.kappa).mean; rtol = 1.0e-10)
    @test isapprox(distribution(obs_host.obdm).mean, distribution(obs_ka.obdm).mean; rtol = 1.0e-10, atol = 1.0e-12)
    @test check_invariants(r_ka)
end
