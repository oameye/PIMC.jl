# The non-classical rotational inertia of ideal bosons in a harmonic trap against its exact
# finite-M value (docs/derivations.md §15): one particle, whose fraction is positive without
# exchange, and three bosons in two and three dimensions with the canonical and worm moves.
using PIMC, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))

@testset "Rotating trap, $name" for (name, N, d, β, M, build, seed) in (
        ("one particle", 1, 2, 1.0, 10, s -> (Displace(1.0), Reshape(5)), 51),
        ("three bosons, canonical moves", 3, 2, 2.0, 16, canonical_moves, 52),
        ("three bosons in 3D, worm moves", 3, 3, 2.0, 16, worm_moves, 53),
    )
    s = System(HarmonicTrap(1.0); N, M, β, L = 200.0, dim = d, seed)
    (F,) = sample!(s, build(s), (RotationalSuperfluidFraction(s),); thermalisation = 50_000, steps = 1_500_000)
    exact, _, _ = trapped_bosons_rotation(β, M, d, N)
    @info "rotating trap, $name" exact sampled = estimate(F) deviation = (estimate(F).mean - exact) / estimate(F).error
    @test agrees(estimate(F), exact)
end
