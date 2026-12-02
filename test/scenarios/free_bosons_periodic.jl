# Four free bosons in a periodic box against the exact energy and cycle-length fractions.
# The box is comparable to the thermal wavelength, so paths that wind around it and long
# permutation cycles both carry weight. The default move sets run next to an explicit one, so
# the worm moves are checked where periodic images matter.
using PIMC, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))

explicit_moves(s) = (Displace(1.0), Reshape(8), Permute(6))

@testset "Free bosons in a periodic box, $name moves" for (name, build, seed) in
    (("explicit", explicit_moves, 33), ("canonical", canonical_moves, 35), ("worm", worm_moves, 36))
    N, M, β, L, λ = 4, 16, 1.0, 4.0, 0.5
    s = System(NoPotential(); N, M, β, L, λ, seed)
    E, C = sample!(
        s, build(s), (ThermodynamicEnergy(s), PermutationCycles(s));
        thermalisation = 50_000, steps = 1_500_000,
    )
    exact, fractions = free_bosons(β, L, λ, 2, N)
    _, sampled = distribution(C)
    @info "free bosons, $name moves" exact energy = estimate(E) exchange = estimate(C) exact_exchange = 1 - fractions[1] fractions sampled
    @test agrees(estimate(E), exact)
    @test agrees(estimate(C), 1 - fractions[1])
    @test sampled ≈ fractions atol = 0.02
end

# One particle on a ring shorter than its thermal wavelength: most of the weight is in paths
# that wind around the ring, which only a bridge to a periodic image of its end point can
# reach. Without winding the energy would be the equipartition value d/2β.
@testset "One free particle on a short ring winds around it" begin
    M, β, L, λ = 16, 1.0, 2.0, 0.5
    s = System(NoPotential(); N = 1, M, β, L, λ, dim = 1, seed = 34)
    (E,) = sample!(s, (Displace(0.5), Reshape(12)), (ThermodynamicEnergy(s),); steps = 1_000_000)
    exact, _ = free_bosons(β, L, λ, 1, 1)
    @info "free particle on a ring" exact energy = estimate(E) equipartition = 1 / 2β
    @test agrees(estimate(E), exact)
    @test !agrees(estimate(E), 1 / 2β)
end
