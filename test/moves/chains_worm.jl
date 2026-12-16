# Worm moves, GrandCanonical, and G-sector observables on KernelEx(HostLoop()):
# exact finite-M statistics, sector-weight tuning, and invariant checks after write-back.
# (KernelAbstractions.CPU() backend parity is in test/gpu/smoke.jl and test/gpu/worm.jl.)
using PathIntegralMonteCarlo, Test
using PathIntegralMonteCarlo: ChainFirst, HostLoop, check_invariants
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
