# Absolute normalisation of the worm sector (docs/derivations.md §12.5): the fraction of the
# chain spent in the G sector against its exact value for ideal particles, for several sector
# weights, with the permutation cycles, the periodic images and the gap range in the
# reference (test/helpers/worm_references.jl, checked in test/moves/worm_references.jl).
#
# The gap-limited tests of m̄ = 2 and 3 take 10⁴ samples and the free-torus tests of sector
# weights 0.3 and 0.5 take 2·10⁴, against 4·10⁴ for the others: at those numbers the reference
# for a gap range m̄ ± 1 lies 16 or more errors away, and on the free torus that for one boson
# fewer 9 or more.
#
# Every system here lives on a torus on which the inverse acceptance of Close is bounded by a
# small number (§12.5), so that sojourns in G have all their moments and the replica spread
# is an error bar. In an unbounded trap it is not, which makes a precise comparison
# meaningless there.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "worm_references.jl"))

const β, M, L, d = 3.0, 6, 3.0, 2
ring_trap(N, seed) = System(HarmonicTrap(1.0); N, M, β, L, dim = d, λ = 0.5, seed)

@testset "Close is bounded on the systems of these tests" begin
    # the unit trap on the cell reaches d L²/8 in its corners
    @test close_ratio_bound(; L, λ = 0.5, τ = β / M, d, sector_weight = 1.0, mbar = M - 1, vmax = d * L^2 / 8) < 100
    @test close_ratio_bound(; L = 2.5, λ = 0.5, τ = 1 / 4, d, sector_weight = 0.5, mbar = 3, vmax = 0.0) < 100
end

@testset "G-sector fraction of $N bosons in a trap on a torus, sector weight $w" for (N, w, seed) in
    ((2, 0.05, 1000), (2, 0.2, 2000), (2, 1.0, 3000), (3, 0.2, 4000))
    moves() = (OpenClose(M - 1; sector_weight = w), AdvanceRecede(2), Swap(3), Reshape(3), Displace(0.5))
    g = g_fraction(r -> ring_trap(N, seed + r), moves)
    exact = ring_trap_sector_probability(β, M, L, d, N; sector_weight = w, mbar = M - 1)
    @info "G-sector fraction, trap on a torus" N w exact sampled = g pull = (g[1] - exact) / g[2]
    @test agrees(g, exact)
end

# Without Swap two particles stay distinguishable: only the identity permutation is sampled,
# and the two head particles together carry the one-particle ratio.
@testset "G-sector fraction of two distinguishable particles" begin
    w = 0.2
    moves() = (OpenClose(M - 1; sector_weight = w), AdvanceRecede(2), Reshape(3), Displace(0.5))
    g = g_fraction(r -> ring_trap(2, 5000 + r), moves)
    exact = ring_trap_sector_probability(β, M, L, d, 1; sector_weight = w, mbar = M - 1)
    @info "G-sector fraction, distinguishable" exact sampled = g pull = (g[1] - exact) / g[2]
    @test agrees(g, exact)
end

# The worm records the largest gap m̄ of OpenClose and no move exceeds it: with OpenClose and
# Reshape alone, and with every worm move on two and three bosons.
@testset "G-sector fraction of $N bosons with gaps limited to m̄ = $mbar" for (N, mbar, full, seed, samples) in
    ((1, 2, false, 6000, 10_000), (1, 4, false, 7000, 40_000), (2, 3, true, 7500, 10_000), (3, 2, true, 7700, 10_000))
    w = 0.2
    moves() = full ? (OpenClose(mbar; sector_weight = w), AdvanceRecede(2), Swap(3), Reshape(3), Displace(0.5)) :
        (OpenClose(mbar; sector_weight = w), Reshape(3))
    g = g_fraction(r -> ring_trap(N, seed + r), moves; samples)
    exact = ring_trap_sector_probability(β, M, L, d, N; sector_weight = w, mbar)
    @info "G-sector fraction, limited gaps" N mbar exact sampled = g pull = (g[1] - exact) / g[2]
    @test agrees(g, exact)
end

@testset "G-sector fraction of $N free bosons on the torus, sector weight $w" for (N, w, seed, samples) in
    ((1, 0.3, 8000, 20_000), (3, 0.1, 9000, 40_000), (3, 0.5, 10000, 20_000))
    β, M, L, λ = 1.0, 4, 2.5, 0.5
    moves() = (OpenClose(M - 1; sector_weight = w), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))
    g = g_fraction(r -> System(NoPotential(); N, M, β, L, λ, seed = seed + r), moves; samples)
    exact = free_sector_probability(β, M, L, λ, d, N; sector_weight = w, mbar = M - 1)
    @info "G-sector fraction, free torus" N w exact sampled = g pull = (g[1] - exact) / g[2]
    @test agrees(g, exact)
end
