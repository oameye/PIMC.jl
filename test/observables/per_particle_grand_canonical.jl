# Estimators per particle and per pair in the grand-canonical ensemble (docs/derivations.md
# §12.9): the exchange fraction ⟨particles in exchange cycles⟩/⟨N⟩, the cycle-length
# fractions ⟨particles in cycles of length k⟩/⟨N⟩, the winding superfluid fraction
# L²⟨W²⟩/(2dλβ⟨N⟩) and its local profile, and the mean square pair distance
# ⟨Σ_pairs r²⟩/⟨N(N - 1)/2⟩. Each reference weights the exact finite-M canonical values of
# n = 0..capacity particles with P(n) ∝ e^{βμn} Z_n, cut off at the capacity like the sampled
# ensemble. The average of the per-sample ratios, Σₙ P(n) aₙ/bₙ over the samples with bₙ > 0,
# differs from each reference by many errors; the tests show that they resolve it.
using PIMC, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "replicas.jl"))

ring_moves(M) = (OpenClose(M - 1; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))

"""
Exact grand-canonical references of ideal bosons on a ring of length L: the fractions of
particles in cycles of each length 1..capacity, the exchange fraction and the winding
superfluid fraction, each a ratio of averages over P(n); and the two averages of per-sample
ratios that the estimators must not return. Free links are exact at any M.
"""
function free_ring_grand_canonical(β, L, λ, μ, capacity; mmax = 200)
    z(k) = sum(exp(-k * β * λ * (2π * m / L)^2) for m in (-mmax):mmax)
    Z, _ = ideal_boson_ladder(z, k -> 0.0, capacity)
    P = grand_canonical_weights(Z, β, μ)
    N = sum(n * P[n + 1] for n in 0:capacity)
    # particles in cycles of length k among n: z_k Z_{n-k}/Z_n
    cycles = [sum(P[n + 1] * z(k) * Z[n - k + 1] / Z[n + 1] for n in k:capacity) for k in 1:capacity]
    W² = [n == 0 ? 0.0 : first(free_boson_winding(β, L, λ, 1, n)) for n in 0:capacity]
    occupied = 1 - P[1]
    return (;
        fractions = cycles ./ N,
        exchange = 1 - cycles[1] / N,
        superfluid = L^2 * sum(P .* W²) / (2λ * β * N),
        exchange_per_sample = sum(P[n + 1] * (1 - z(1) * Z[n] / (n * Z[n + 1])) for n in 1:capacity) / occupied,
        superfluid_per_sample = sum(P[n + 1] * L^2 * W²[n + 1] / (2λ * β * n) for n in 1:capacity) / occupied,
    )
end

# At μ = 0 P(n) is close to uniform on 0..4; at μ = -1 it falls by about e per particle and
# most samples are empty, which a ratio of averages leaves out of the denominator.
@testset "Exchange and winding superfluid fraction of free bosons on a ring, grand-canonical, μ = $μ" for (μ, seed) in
    ((0.0, 51), (-1.0, 52))
    β, M, L, λ, capacity = 1.0, 4, 2.5, 0.5, 4
    exact = free_ring_grand_canonical(β, L, λ, μ, capacity)
    s = System(NoPotential(); N = 1, M, β, L, λ, dim = 1, seed, ensemble = GrandCanonical(μ; capacity))
    moves = ring_moves(M)
    C, F = PermutationCycles(s), WindingSuperfluidFraction(s)
    thermalise!(s, moves; steps = 20_000)
    measure!(s, moves, (C, F); steps = 2_000_000, every = 5)
    @info "free bosons on a ring, grand-canonical, μ = $μ" exact estimate(C) estimate(F)
    @test agrees(estimate(C), exact.exchange)
    @test agrees(estimate(F), exact.superfluid)
    @test !agrees(estimate(C), exact.exchange_per_sample)
    @test !agrees(estimate(F), exact.superfluid_per_sample)
end

# The cycle-length fractions and the local superfluid fraction, flat at the global value in a
# uniform system, from independent replicas: the bins of one chain are correlated.
@testset "Cycle lengths and local superfluid fraction of free bosons on a ring, grand-canonical" begin
    β, M, L, λ, μ, capacity, nbins = 1.0, 4, 2.5, 0.5, 0.0, 4, 8
    exact = free_ring_grand_canonical(β, L, λ, μ, capacity)
    rows = replicas(60_000 .+ (1:24)) do seed
        s = System(NoPotential(); N = 1, M, β, L, λ, dim = 1, seed, ensemble = GrandCanonical(μ; capacity))
        moves = ring_moves(M)
        C, F = PermutationCycles(s), WindingSuperfluidFraction(s; nbins)
        thermalise!(s, moves; steps = 20_000)
        measure!(s, moves, (C, F); steps = 300_000, every = 5)
        vcat(distribution(C).mean, distribution(F).mean)
    end
    expected = vcat(exact.fractions, fill(exact.superfluid, nbins))
    @info "free bosons on a ring, grand-canonical, cycles and local superfluid fraction" expected = repr(round.(expected; sigdigits = 4)) largest_deviation(rows, expected)
    # a dozen columns, each a mean over 24 replicas: five errors, as in `vanishes`
    @test vanishes(rows, expected)
end

# Up to three bosons in a trap with a harmonic pair interaction: two particles have one pair,
# three have three, so the pairs of N = 3 count three times in the mean square pair distance.
# The exchange fraction mixes the two-particle exchange with the cycles of three.
@testset "Pair distance and exchange fraction of interacting bosons in a trap, grand-canonical" begin
    β, M, d, μ, κ, L, capacity = 1.0, 10, 1, 1.5, 1.0, 12.0, 3
    Z = harmonic_boson_ladder(β, M, d; κ)
    P = grand_canonical_weights(Z, β, μ)
    N = sum(n * P[n + 1] for n in 0:capacity)
    r²₂, p₂ = exact_pair_r2(β, M, d; κ, bosons = true), exchange_probability(β, M, d, κ)
    _, r²₃, exchanged₃ = exact_3bosons(β, M, d; κ)
    r² = (P[3] * r²₂ + 3 * P[4] * r²₃) / (P[3] + 3 * P[4])
    exchange = (2 * P[3] * p₂ + 3 * P[4] * exchanged₃) / N
    s = System(HarmonicTrap(1.0), HarmonicInteraction(κ); N = 1, M, β, L, dim = d, seed = 53, ensemble = GrandCanonical(μ; capacity))
    moves = (OpenClose(M ÷ 2; weight = 4), AdvanceRecede(3), Swap(4), Reshape(4), Displace(1.0))
    G, C = PairDistance(s), PermutationCycles(s)
    thermalise!(s, moves; steps = 20_000)
    measure!(s, moves, (G, C); steps = 1_000_000, every = 10)
    r²_per_sample = (P[3] * r²₂ + P[4] * r²₃) / (P[3] + P[4])
    exchange_per_sample = (P[3] * p₂ + P[4] * exchanged₃) / (1 - P[1])
    @info "interacting bosons in a trap, grand-canonical" r² estimate(G) r²_per_sample exchange estimate(C) exchange_per_sample
    @test agrees(estimate(G), r²)
    @test agrees(estimate(C), exchange)
    @test !agrees(estimate(G), r²_per_sample)
    @test !agrees(estimate(C), exchange_per_sample)
end

# In the canonical ensemble the estimators keep their per-sample form, and in either
# ensemble an observable fits only the ensemble it was built for.
@testset "Ensemble of the per-particle estimators" begin
    gc = System(NoPotential(); N = 0, M = 4, β = 1.0, L = 2.5, dim = 1, seed = 1, ensemble = GrandCanonical(0.0; capacity = 4))
    # N equals the capacity of gc, so the sizes fit and only the ensemble differs
    canonical = System(NoPotential(); N = 4, M = 4, β = 1.0, L = 2.5, dim = 1, seed = 1)
    for build in (PairDistance, PermutationCycles, WindingSuperfluidFraction, s -> WindingSuperfluidFraction(s; nbins = 4))
        @test_throws ArgumentError measure!(gc, ring_moves(4), (build(canonical),); steps = 10)
        @test_throws ArgumentError measure!(canonical, canonical_moves(canonical), (build(gc),); steps = 10)
    end
    @test_throws ArgumentError PairDistance(System(NoPotential(); N = 0, M = 4, β = 1.0, L = 2.5, dim = 1, ensemble = GrandCanonical(0.0; capacity = 1)))
    # an empty system holds no particle and no pair: the ratios have nothing to divide by
    C, G = PermutationCycles(gc), PairDistance(gc)
    measure!(gc, (Displace(1.0),), (C, G); steps = 10)
    @test_throws ArgumentError distribution(C)
    @test_throws ArgumentError estimate(C)
    @test_throws ArgumentError estimate(G)
end
