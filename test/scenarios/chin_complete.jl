# Complete Chin action validation against exact finite-M results (issues #236, #237, #238):
# 1. Position estimators (#237): Density, PairDistance, RotationalSuperfluidFraction,
#    local WindingSuperfluidFraction, StructureFactor.
# 2. Pair potentials in the primitive approximation (#238): total force on alternating slices
#    with HarmonicInteraction for 2 and 3 bosons, thermodynamic and virial energy, pair distance.
# 3. Worm moves and G-sector estimators (#236): OpenClose, AdvanceRecede, Swap, GrandCanonical,
#    GreensFunction, OneBodyDensityMatrix, CondensateFraction, RegionDensityMatrix, Compressibility.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "worm_references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))

@testset "Position estimators: exact finite-M convergence as τ⁴ (#237)" begin
    β = 4.0
    exact_x2 = coth(β / 2) / 2
    for α in (0.0, 0.3, 1.0)
        err(M) = abs(chin_shifted_x2(chin_cell_angles(M, true), β / M, 1.0, M, α) - exact_x2)
        @test log2(err(32) / err(64)) ≈ 4 atol = 0.05
    end
    # Exact rotational superfluid fraction converges as τ⁴
    n_bose = 1 / (exp(β) - 1)
    exact_rot = 1 - 2β * n_bose * (n_bose + 1) / (2n_bose + 1)
    rot_err(M) = abs(first(chin_trapped_bosons_rotation(β, M, 2, 1, 0.3)) - exact_rot)
    @test log2(rot_err(32) / rot_err(64)) ≈ 4 atol = 0.05
end

@testset "Position estimators: Density, PairDistance, RotationalSuperfluidFraction (#237)" begin
    # 1D Density against exact finite-M Chin two-Gaussian mixture
    β, M, α = 3.0, 6, 0.3
    s1 = System(HarmonicTrap(1.0); N = 1, M, β, L = 20.0, dim = 1, action = Chin(; α), seed = 2371, initial_extent = 2.0)
    (D,) = sample!(s1, canonical_moves(s1), (Density(s1; nbins = 40),); thermalisation = 20_000, steps = 600_000)
    axis, mean_d, err_d = distribution(D)
    exact_d = chin_density_1d(axis, β, M, α)
    # Check bins near the cloud centre where density is significant
    central = findall(x -> abs(x) < 2.0, axis)
    pulls = [(mean_d[i] - exact_d[i]) / err_d[i] for i in central if err_d[i] > 0]
    @info "Chin 1D Density" max_pull = maximum(abs, pulls) rms_pull = sqrt(sum(abs2, pulls) / length(pulls))
    @test maximum(abs, pulls) < 4.0

    # 2D PairDistance and RotationalSuperfluidFraction for 2 bosons
    s2 = System(HarmonicTrap(1.0); N = 2, M, β, L = 40.0, dim = 2, action = Chin(; α), seed = 2372, initial_extent = 2.0)
    G, R, gr = sample!(
        s2, canonical_moves(s2), (PairDistance(s2; rmax = 6.0), RotationalSuperfluidFraction(s2; rmax = 6.0), PairCorrelation(s2; nbins = 30, rmax = 6.0));
        thermalisation = 30_000, steps = 800_000,
    )
    exact_r2 = chin_pair_r2(β, M, 2, α; κ = 0.0, bosons = true)
    exact_rot, _, _ = chin_trapped_bosons_rotation(β, M, 2, 2, α)
    @info "Chin N=2 position estimators" exact_r2 sampled_r2 = estimate(G) exact_rot sampled_rot = estimate(R)
    @test agrees(estimate(G), exact_r2)
    @test !agrees(estimate(G), exact_pair_r2(β, M, 2; κ = 0.0, bosons = true))
    @test agrees(estimate(R), exact_rot)
    # PairCorrelation weighs the slices of each parity by c_j; the workgroup kernel is held to
    # this host estimator bin by bin in test/gpu/centroid_virial_and_gr.jl
    axis_g, mean_g, err_g = distribution(gr)
    exact_g = chin_pair_correlation_2d(axis_g, 6.0 / 30, 40.0, β, M, α; κ = 0.0, bosons = true)
    pulls_g = [(mean_g[i] - exact_g[i]) / err_g[i] for i in eachindex(axis_g) if axis_g[i] < 4.0 && err_g[i] > 0]
    @info "Chin N=2 PairCorrelation" max_pull = maximum(abs, pulls_g) rms_pull = sqrt(sum(abs2, pulls_g) / length(pulls_g))
    @test maximum(abs, pulls_g) < 4.0

    # StructureFactor on a torus: S(0) = N in canonical ensemble
    st = System(NoPotential(); N = 2, M = 6, β = 1.0, L = 4.0, dim = 2, action = Chin(; α), seed = 2373)
    (Sf,) = sample!(st, canonical_moves(st), (StructureFactor(st; nmax = 2),); thermalisation = 5_000, steps = 50_000)
    _, S_mean, _ = distribution(Sf)
    @test S_mean[1] ≈ 2.0 atol = 1.0e-12
end

@testset "Pair potential with total force: convergence and exact finite-M (#238)" begin
    # Exact energy of 3 bosons with HarmonicInteraction(2.0) converges as τ⁴
    β, κ, α = 4.0, 2.0, 0.3
    exact_e(M) = first(chin_pair_bosons(β, M, 2, 3, α; κ))
    @test log2((exact_e(64) - exact_e(128)) / (exact_e(128) - exact_e(256))) ≈ 4 atol = 0.05

    # 2 bosons with HarmonicInteraction(1.5), canonical moves
    β2, M2, κ2 = 3.0, 6, 1.5
    s2 = System(HarmonicTrap(1.0), HarmonicInteraction(κ2); N = 2, M = M2, β = β2, L = 40.0, dim = 2, action = Chin(; α), seed = 2381, initial_extent = 2.0)
    E, Ev, C, G = sample!(
        s2, canonical_moves(s2),
        (ThermodynamicEnergy(s2), VirialEnergy(s2), PermutationCycles(s2), PairDistance(s2; rmax = 6.0));
        thermalisation = 30_000, steps = 800_000,
    )
    @test PathIntegralMonteCarlo.check_invariants(s2)
    exact_E2 = chin_energy_2(β2, M2, 2, α; κ = κ2, bosons = true)
    exact_p2 = chin_pair_exchange_probability(β2, M2, 2, α, κ2)
    exact_r2 = chin_pair_r2(β2, M2, 2, α; κ = κ2, bosons = true)
    @info "Chin pair N=2" exact_E2 E = estimate(E) Ev = estimate(Ev) exact_p2 C = estimate(C) exact_r2 G = estimate(G)
    @test agrees(estimate(E), exact_E2)
    @test agrees(estimate(Ev), exact_E2)
    @test agrees(estimate(C), exact_p2)
    @test agrees(estimate(G), exact_r2)

    # 3 bosons with HarmonicInteraction(1.0), worm moves (total force with 2 pair terms per particle)
    β3, M3, κ3 = 2.0, 6, 1.0
    s3 = System(HarmonicTrap(1.0), HarmonicInteraction(κ3); N = 3, M = M3, β = β3, L = 40.0, dim = 2, action = Chin(; α), seed = 2382, initial_extent = 2.0)
    E3, Ev3, C3 = sample!(
        s3, worm_moves(s3), (ThermodynamicEnergy(s3), VirialEnergy(s3), PermutationCycles(s3));
        thermalisation = 40_000, steps = 800_000,
    )
    @test PathIntegralMonteCarlo.check_invariants(s3)
    exact_E3, fractions3 = chin_pair_bosons(β3, M3, 2, 3, α; κ = κ3)
    @info "Chin pair N=3 (worm)" exact_E3 E = estimate(E3) Ev = estimate(Ev3) exact_ex = 1 - fractions3[1] C = estimate(C3)
    @test agrees(estimate(E3), exact_E3)
    @test agrees(estimate(Ev3), exact_E3)
    @test agrees(estimate(C3), 1 - fractions3[1])
end

@testset "Worm moves stationarity on Chin (#236)" for (name, moves_fn, seed) in (
        ("OpenClose", () -> (OpenClose(3; sector_weight = 0.2, weight = 6), Reshape(3), Swap(3)), 2361),
        ("AdvanceRecede", () -> (OpenClose(3; sector_weight = 0.2), AdvanceRecede(2; weight = 6), Reshape(3), Swap(3)), 2362),
        ("Swap", () -> (OpenClose(3; sector_weight = 0.2), AdvanceRecede(2), Reshape(3), Swap(3; weight = 6)), 2363),
    )
    β, M, α = 3.0, 6, 0.3
    s = System(HarmonicTrap(1.0); N = 2, M, β, L = 40.0, dim = 2, action = Chin(; α), seed, initial_extent = 2.0)
    moves = moves_fn()
    E, Ev, C = sample!(s, moves, (ThermodynamicEnergy(s), VirialEnergy(s), PermutationCycles(s)); thermalisation = 30_000, steps = 600_000)
    @test PathIntegralMonteCarlo.check_invariants(s)
    exact_E = chin_energy_2bosons(β, M, 2, α)
    exact_p = chin_exchange_probability(β, M, 2, α)
    @info "Chin worm stationarity ($name)" exact_E E = estimate(E) Ev = estimate(Ev) exact_p C = estimate(C)
    @test agrees(estimate(E), exact_E)
    @test agrees(estimate(Ev), exact_E)
    @test agrees(estimate(C), exact_p)
end

@testset "G-sector weight P(G) and GreensFunction on ring trap under Chin (#236)" begin
    β, M, L, d, N, α = 3.0, 6, 3.0, 2, 2, 0.3
    mbar, w = 3, 0.3
    exact_PG = chin_ring_trap_sector_probability(β, M, L, d, N, α; mbar, sector_weight = w, n = 160)
    exact_G = chin_ring_trap_greens_function(β, M, L, d, N, α; mbar, nmax = 1, n = 160)

    s = System(HarmonicTrap(1.0); N, M, β, L, dim = d, action = Chin(; α), seed = 2364)
    moves = (Displace(0.5), Reshape(3), OpenClose(mbar; sector_weight = w), AdvanceRecede(2), Swap(3))
    G = GreensFunction(s, moves; nmax = 1, regrowths = 4)
    thermalise!(s, moves; steps = 30_000)
    exact_PG = chin_ring_trap_sector_probability(β, M, L, d, N, α; mbar, sector_weight = sector_weight(moves[3]), n = 160)
    # Sample P(G) with BinningAccumulator and G(k, gτ) with GreensFunction
    pg_acc = PathIntegralMonteCarlo.BinningAccumulator()
    for _ in 1:600
        measure!(s, moves, (G,); steps = 1_000, every = 10)
        push!(pg_acc, sector(s) == Sector.G ? 1.0 : 0.0)
    end
    _, G_mean, G_err = distribution(G)
    @info "Chin ring trap G(k, gτ)" exact_G G_mean G_err exact_PG sampled_PG = estimate(pg_acc)
    @test agrees(estimate(pg_acc), exact_PG)
    for idx in eachindex(exact_G)
        @test agrees((; mean = G_mean[idx], error = G_err[idx]), exact_G[idx])
    end
end

@testset "GrandCanonical with pair potential under Chin (#236, #238)" begin
    β, M, d, α, κ, μ, cap = 2.0, 6, 2, 0.3, 1.0, 2.0, 5
    Z, E_ladder = chin_pair_ladder(β, M, d, cap, α; κ)
    ref = grand_canonical_moments(Z, E_ladder, β, μ; V = 40.0^d)

    s = System(
        HarmonicTrap(1.0), HarmonicInteraction(κ);
        N = 2, M, β, L = 40.0, dim = d, action = Chin(; α), seed = 2365, initial_extent = 2.0,
        ensemble = GrandCanonical(μ; capacity = cap),
    )
    moves = (Displace(0.8), Reshape(3), OpenClose(3; sector_weight = 0.2), AdvanceRecede(2), Swap(3))
    E, Nobs, K = sample!(
        s, moves, (ThermodynamicEnergy(s), ParticleNumber(s), Compressibility(s));
        thermalisation = 40_000, steps = 800_000,
    )
    @test PathIntegralMonteCarlo.check_invariants(s)
    @info "Chin GrandCanonical pair" exact_N = ref.N N = estimate(Nobs) exact_E = ref.energy E = estimate(E) exact_K = ref.compressibility K = estimate(K)
    @test agrees(estimate(Nobs), ref.N)
    @test agrees(estimate(E), ref.energy)
    @test agrees(estimate(K), ref.compressibility)
end

@testset "CondensateFraction, OneBodyDensityMatrix, RegionDensityMatrix on Chin (#236)" begin
    # Free bosons on a torus: Chin = exact free propagator, so all G-sector estimators match exact free bosons
    β, M, L, d, N, α = 1.0, 6, 2.5, 2, 2, 0.3
    s = System(NoPotential(); N, M, β, L, dim = d, action = Chin(; α), seed = 2366)
    moves = (Displace(0.8), Reshape(3), OpenClose(4; sector_weight = 0.3), AdvanceRecede(2), Swap(3))
    C = CondensateFraction(s, moves)
    O = OneBodyDensityMatrix(s, moves; nbins = 12, rmax = L / 2)
    R = RegionDensityMatrix(s, moves, Cells(4))
    sample!(s, moves, (C, O, R); thermalisation = 20_000, steps = 300_000)
    Z = canonical_partition_functions(k -> free_cycle(k, β, L, 0.5).z^d, N)
    exact_n0 = sum(Z[N - k + 1] / Z[N + 1] for k in 1:N) / N
    no = natural_orbital(R)
    @info "Chin free torus G-sector" exact_n0 condensate = estimate(C) natural_orbital = (; mean = no.fraction, error = no.error)
    @test agrees(estimate(C), exact_n0)
    @test agrees((; mean = no.fraction, error = no.error), exact_n0)
    _, nr_mean, _ = distribution(O)
    @test all(isfinite, nr_mean) && any(>(0), nr_mean)
end
