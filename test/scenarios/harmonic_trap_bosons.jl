# Three and four ideal bosons in a 2D harmonic trap against the exact finite-M energy and
# cycle-length fractions from the recursion over cycle partition functions. The default move
# sets are used, the canonical one for N = 3 and the worm one for N = 4, so this also checks
# that they sample the right distribution.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))

@testset "Harmonic trap, $N bosons, $name moves" for (N, name, build, seed) in
    ((3, "canonical", canonical_moves, 31), (4, "worm", worm_moves, 32))
    β, M = 1.5, 12
    s = System(HarmonicTrap(1.0); N, M, β, L = 200.0, seed)
    E, Ev, C = sample!(
        s, build(s), (ThermodynamicEnergy(s), VirialEnergy(s), PermutationCycles(s));
        thermalisation = 50_000, steps = 1_500_000,
    )
    exact, fractions = trapped_bosons(β, M, 2, N)
    lengths, sampled = distribution(C)
    @info "N=$N bosons, $name moves" exact thermodynamic = estimate(E) virial = estimate(Ev) exchange = estimate(C) exact_exchange = 1 - fractions[1] fractions sampled
    @test agrees(estimate(E), exact)
    @test agrees(estimate(Ev), exact)
    @test agrees(estimate(C), 1 - fractions[1])
    @test lengths == 1:N
    @test sampled ≈ fractions atol = 0.02
end
