# Numerical validation of docs/derivations.md §12.8 and §12.10 with an interaction that is
# not harmonic: the worm moves insert and remove worldlines that carry an exact pair
# propagator, and leave the exact distribution of N invariant.
#
# Without an external potential the pair-product weight of two particles on a ring is their
# exact propagator over each time step, so Z_0 = 1, Z_1 (`free_cycle`) and Z_2 (Bethe ansatz,
# `ring_pair` and `hard_rod_pair`) hold at every M (test/scenarios/lieb_liniger_ring.jl,
# test/scenarios/hard_rods_ring.jl). The capacity of two cuts the sampled ensemble where the
# reference cuts the sum Z_GC = Σ_N e^{βμN} Z_N, so neither is truncated. What the pair
# action leaves out on the ring, the other images of the links and of contact, weighs below
# exp(-L²/(8σ)) = e⁻²⁰ per link (σ = 2λτ = 0.1, L = 4).
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "lieb_liniger.jl"))
include(joinpath(@__DIR__, "..", "helpers", "hard_rods.jl"))

const β, M, L, λ, μ, capacity = 1.0, 10, 4.0, 0.5, 1.0, 2

const ideal = ideal_boson_ladder(k -> free_cycle(k, β, L, λ).z, k -> free_cycle(k, β, L, λ).energy, capacity)

"""Exact grand-canonical moments of up to two bosons whose pair has partition function and energy `pair`."""
function pair_ensemble(pair)
    Z, E = ideal
    return grand_canonical_moments([Z[1], Z[2], pair.Z], [E[1], E[2], pair.energy], β, μ; V = L)
end

@testset "Bethe ansatz: the normalisation of Z₂" begin
    # g → 0: two ideal bosons, (z₁² + z₂)/2, from the cycle recursion
    @test ring_pair(1.0e-9, β, L).Z ≈ ideal[1][3] rtol = 1.0e-8
    # g = Inf: hard points, rods of length 0
    @test ring_pair(Inf, β, L).Z ≈ hard_rod_pair(0.0, β, L).Z rtol = 1.0e-10
end

# ⟨N⟩, the energy and P(0), P(2) against the exact ensemble; P(1) follows from the two. The
# ideal-boson ensemble at the same μ, which an insertion blind to the pair action would
# sample, lies 0.11 (contact) and 0.43 (rods) away in ⟨N⟩, about 50 and 140 standard errors.
@testset "$name on a ring, worm moves" for (name, U, pair, seed) in (
        ("Contact pair g = 2", LiebLinigerInteraction(2.0), ring_pair(2.0, β, L), 91),
        ("Hard rods a = 0.5", HardRodInteraction(0.5), hard_rod_pair(0.5, β, L), 92),
    )
    exact = pair_ensemble(pair)
    s = System(NoPotential(), U; N = 1, M, β, L, λ, dim = 1, seed, ensemble = GrandCanonical(μ; capacity))
    moves = worm_moves(s)
    n, E = ParticleNumber(s), ThermodynamicEnergy(s)
    thermalise!(s, moves; steps = 20_000)
    measure!(s, moves, (n, E); steps = 4_000_000, every = 10)
    P = distribution(n)
    @info name exact.N N = estimate(n) exact.energy energy = estimate(E) exact.P P = P.mean
    @test agrees(estimate(n), exact.N)
    @test agrees(estimate(E), exact.energy)
    @test agrees((P.mean[1], P.error[1]), exact.P[1])
    @test agrees((P.mean[3], P.error[3]), exact.P[3])
    @test !agrees(estimate(n), grand_canonical_moments(ideal..., β, μ; V = L).N)
end
