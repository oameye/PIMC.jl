# The worm benchmark of the thesis (arXiv:2406.03959, implementation chapter, tables of one
# and two bosons): the two-dimensional trap at T = 1 with 100 beads, both energy estimators.
# There the energy was biased once Advance/Recede joined Open/Close. Here the same move sets
# are compared with the exact finite-M values (docs/derivations.md §12.4). Without Swap two
# particles stay distinguishable and the reference is twice the one-particle energy, the
# 4.328 of the thesis table; with Swap the particles are bosons and the energy is lower.
using PIMC, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))

const β, M, d = 1.0, 100, 2

open_advance(s) = (Displace(1.0), Reshape(25; weight = 4), OpenClose(M - 1), AdvanceRecede(25))
open_advance_swap(s) = (open_advance(s)..., Swap(25))

@testset "Thesis worm benchmark, $N particles, $name" for (N, name, build, exact, seed) in (
        (1, "Open/Close and Advance/Recede", open_advance, exact_energy_1(β, M, d), 71),
        (2, "Open/Close and Advance/Recede", open_advance, exact_energy_2boltzmannons(β, M, d), 72),
        (2, "with Swap", open_advance_swap, exact_energy_2bosons(β, M, d), 73),
        (2, "default worm moves", worm_moves, exact_energy_2bosons(β, M, d), 74),
    )
    s = System(HarmonicTrap(1.0); N, M, β, L = 200.0, dim = d, λ = 0.5, seed, initial_extent = 2.0)
    E, V = sample!(s, build(s), (ThermodynamicEnergy(s), VirialEnergy(s)); thermalisation = 50_000, steps = 2_000_000, every = 2)
    pull(o) = (estimate(o).mean - exact) / estimate(o).error
    @info "thesis worm benchmark" N name exact thermodynamic = estimate(E) virial = estimate(V) pulls = (pull(E), pull(V))
    @test agrees(estimate(E), exact)
    @test agrees(estimate(V), exact)
end
