# Four free bosons in a periodic box against the exact energy, cycle-length fractions and
# winding-number distribution, and with it the superfluid fraction.
# The box is comparable to the thermal wavelength, so paths that wind around it and long
# permutation cycles both carry weight. The default move sets run next to an explicit one, so
# the worm moves are checked where periodic images matter.
using PIMC, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))

explicit_moves(s) = (Displace(1.0), Reshape(8), Permute(6))
normalize_weights(w) = w ./ sum(w)

@testset "Free bosons in a periodic box, $name moves" for (name, build, seed) in
    (("explicit", explicit_moves, 33), ("canonical", canonical_moves, 35), ("worm", worm_moves, 36))
    N, M, β, L, λ = 4, 16, 1.0, 4.0, 0.5
    s = System(NoPotential(); N, M, β, L, λ, seed)
    E, C, W, F = sample!(
        s, build(s), (ThermodynamicEnergy(s), PermutationCycles(s), WindingNumber(s; wmax = 4), WindingSuperfluidFraction(s));
        thermalisation = 50_000, steps = 1_500_000,
    )
    exact, fractions = free_bosons(β, L, λ, 2, N)
    W², P = free_boson_winding(β, L, λ, 2, N; wmax = 4)
    _, sampled = distribution(C)
    _, windings = distribution(W)
    @info "free bosons, $name moves" exact energy = estimate(E) exchange = estimate(C) exact_exchange = 1 - fractions[1] fractions sampled
    @info "free bosons, $name moves, winding" W² winding = estimate(W) P windings
    @test agrees(estimate(E), exact)
    @test agrees(estimate(C), 1 - fractions[1])
    @test sampled ≈ fractions atol = 0.02
    @test agrees(estimate(W), W²)
    @test windings ≈ P atol = 0.02
    fraction = L^2 * W² / (2 * 2 * λ * β * N)
    @info "free bosons, $name moves, superfluid fraction" fraction sampled = estimate(F)
    @test agrees(estimate(F), fraction)
end

# One particle on a ring shorter than its thermal wavelength: most of the weight is in paths
# that wind around the ring, which only a bridge to a periodic image of its end point can
# reach. Without winding the energy would be the equipartition value d/2β.
@testset "One free particle on a short ring winds around it" begin
    M, β, L, λ = 16, 1.0, 2.0, 0.5
    s = System(NoPotential(); N = 1, M, β, L, λ, dim = 1, seed = 34)
    E, W, F = sample!(
        s, (Displace(0.5), Reshape(12)), (ThermodynamicEnergy(s), WindingNumber(s; wmax = 3), WindingSuperfluidFraction(s));
        steps = 1_000_000,
    )
    exact, _ = free_bosons(β, L, λ, 1, 1)
    W², P = free_boson_winding(β, L, λ, 1, 1; wmax = 3)
    _, windings = distribution(W)
    @info "free particle on a ring" exact energy = estimate(E) equipartition = 1 / 2β W² winding = estimate(W) P windings
    @test agrees(estimate(E), exact)
    @test !agrees(estimate(E), 1 / 2β)
    # one cycle of one particle: P(W) ∝ exp(-W²L²/4λβ)
    @test P ≈ normalize_weights([exp(-w^2 * L^2 / (4λ * β)) for w in -3:3]) atol = 1.0e-6
    @test agrees(estimate(W), W²)
    @test windings ≈ P atol = 0.01
    # most of the ring is superfluid: ρ_s/ρ = L²⟨W²⟩/2λβ
    fraction = L^2 * W² / (2λ * β)
    @info "free particle on a ring, superfluid fraction" fraction sampled = estimate(F)
    @test fraction > 0.8
    @test agrees(estimate(F), fraction)
end

# A time step so coarse that a single link reaches half way round the ring with probability
# erfc(L/(4√(λτ))) = 0.05: the periodic images of every link carry weight
# (docs/derivations.md §1). Free links are exact at any M, so the references are the same
# momentum sums. The minimum-image length of the links in place of their average over the
# images would give the energy 0.3322 for one particle, five times the exact 0.0700.
# The winding number is not a function of the beads here: each sample is its average over
# the images of the links. The nearest-image winding of the stored path alone reads
# ⟨W²⟩ = 0.171 for one particle where the exact value is 0.215, and P(0) = 0.83 for 0.79.
worm_ring(s) = (OpenClose(2; sector_weight = 0.3), AdvanceRecede(2), Reshape(3), Displace(0.5))
worm_exchange(s) = (OpenClose(2; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(3), Displace(0.5))

@testset "Links that reach across the box, $name" for (name, N, dim, build, seed) in (
        ("one particle, Reshape", 1, 1, s -> (Displace(0.5), Reshape(3)), 41),
        ("one particle, worm", 1, 1, worm_ring, 42),
        ("two bosons, Permute", 2, 1, s -> (Displace(0.5), Reshape(3), Permute(2)), 43),
        ("two bosons, Swap", 2, 1, worm_exchange, 44),
        ("three bosons, canonical moves", 3, 2, canonical_moves, 45),
        ("three bosons, worm moves", 3, 2, worm_moves, 46),
    )
    M, β, L, λ = 4, 1.0, 2.0, 0.5
    s = System(NoPotential(); N, M, β, L, λ, dim, seed)
    E, C, W, F = sample!(
        s, build(s), (ThermodynamicEnergy(s), PermutationCycles(s), WindingNumber(s; wmax = 3), WindingSuperfluidFraction(s));
        steps = 1_500_000,
    )
    exact, fractions = free_bosons(β, L, λ, dim, N)
    W², P = free_boson_winding(β, L, λ, dim, N; wmax = 3)
    _, windings = distribution(W)
    @info "coarse links, $name, winding" W² winding = estimate(W) P windings
    @test agrees(estimate(W), W²)
    @test windings ≈ P atol = 0.01
    N == 1 && @test !agrees(estimate(W), 0.171)
    fraction = L^2 * W² / (2 * dim * λ * β * N)
    @info "coarse links, $name, superfluid fraction" fraction sampled = estimate(F)
    @test agrees(estimate(F), fraction)
    N == 1 && @test !agrees(estimate(F), 0.686)
    @info "coarse links, $name" exact energy = estimate(E) exchange = (N > 1 ? estimate(C) : nothing) exact_exchange = 1 - fractions[1]
    @test agrees(estimate(E), exact)
    N == 1 && @test !agrees(estimate(E), 0.3322)
    N > 1 && @test agrees(estimate(C), 1 - fractions[1])
end

# A box of one coarse time step: L²/(4λτ) = 1.5 at M = 3, so a link has weight in the images
# ±2 and beyond (relative weight up to e⁻³ at |Δ| = L/2), and the winding given the beads
# spreads over several windings. The exact P(W) is taken on a wide window and conditioned on
# |W| ≤ 3 as `distribution` reports it. Each sample is an exact conditional distribution, so
# the sampled P(W) scatters by about 1e-4 around it; summing every link over the images ±1
# only would shift P(W) by 0.008 to 0.01.
@testset "Links that reach several images, $name" for (name, N, build, seed) in (
        ("one particle", 1, s -> (Displace(0.5), Reshape(2)), 47),
        ("two bosons, Permute", 2, s -> (Displace(0.5), Reshape(2), Permute(2)), 48),
        ("two bosons, Swap", 2, s -> (OpenClose(1; sector_weight = 0.3), AdvanceRecede(1), Swap(1), Reshape(2), Displace(0.5)), 49),
    )
    M, β, L, λ = 3, 1.0, 1.0, 0.5
    s = System(NoPotential(); N, M, β, L, λ, dim = 1, seed)
    (W,) = sample!(s, build(s), (WindingNumber(s; wmax = 3),); steps = 300_000)
    W², P = free_boson_winding(β, L, λ, 1, N; wmax = 12)
    inner = normalize_weights(P[10:16])          # windings -3..3
    _, windings = distribution(W)
    @info "several images, $name" W² winding = estimate(W) inner windings
    @test agrees(estimate(W), W²)
    @test windings ≈ inner atol = 1.0e-3
end

# A time step so coarse that a single link reaches half way round the ring with probability
# erfc(L/(4√(λτ))) = 0.05: the periodic images of every link carry weight
# (docs/derivations.md §1). Free links are exact at any M, so the references are the same
# momentum sums. The minimum-image length of the links in place of their average over the
# images would give the energy 0.3322 for one particle, five times the exact 0.0700.
worm_ring(s) = (OpenClose(2; sector_weight = 0.3), AdvanceRecede(2), Reshape(3), Displace(0.5))
worm_exchange(s) = (OpenClose(2; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(3), Displace(0.5))

@testset "Links that reach across the box, $name" for (name, N, dim, build, seed) in (
        ("one particle, Reshape", 1, 1, s -> (Displace(0.5), Reshape(3)), 41),
        ("one particle, worm", 1, 1, worm_ring, 42),
        ("two bosons, Permute", 2, 1, s -> (Displace(0.5), Reshape(3), Permute(2)), 43),
        ("two bosons, Swap", 2, 1, worm_exchange, 44),
        ("three bosons, canonical moves", 3, 2, canonical_moves, 45),
        ("three bosons, worm moves", 3, 2, worm_moves, 46),
    )
    M, β, L, λ = 4, 1.0, 2.0, 0.5
    s = System(NoPotential(); N, M, β, L, λ, dim, seed)
    E, C = sample!(s, build(s), (ThermodynamicEnergy(s), PermutationCycles(s)); steps = 1_500_000)
    exact, fractions = free_bosons(β, L, λ, dim, N)
    @info "coarse links, $name" exact energy = estimate(E) exchange = (N > 1 ? estimate(C) : nothing) exact_exchange = 1 - fractions[1]
    @test agrees(estimate(E), exact)
    N == 1 && @test !agrees(estimate(E), 0.3322)
    N > 1 && @test agrees(estimate(C), 1 - fractions[1])
end
