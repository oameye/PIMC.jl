# The grand-canonical moves under the Takahashi-Imada action with a pair potential
# (docs/derivations.md §17): Insert and Remove of OpenClose, and the whole-worldline steps of
# AdvanceRecede, add and delete a bead on every slice of a worldline, and with it the force
# term of that slice. The distribution of N and the energy of up to three bosons with the
# harmonic pair potential are exact at the finite number of beads
# (`ti_pair_ladder`), cut off at the capacity like the sampled ensemble. The time step is
# large, so that the force term is of the order of the potential term and a move that left
# it out would show.
using PIMC, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))

const β, M, d, μ, κ, L, capacity = 4.0, 4, 2, 2.5, 2.0, 200.0, 3

const Z, E = ti_pair_ladder(β, M, d, capacity; κ)
const exact = grand_canonical_moments(Z, E, β, μ; V = L^d)
# the same ensemble under the primitive action, which the chain must not reproduce
const Zp = harmonic_boson_ladder(β, M, d; κ)
const primitive = grand_canonical_moments(
    Zp, [0.0, exact_energy_1(β, M, d), exact_energy_2(β, M, d; κ, bosons = true), first(exact_3bosons(β, M, d; κ))], β, μ; V = L^d,
)

# Every move in turn carries most of the selection weight.
const SETS = (
    "Insert and Remove" => () -> (Displace(1.0), Reshape(3), OpenClose(2; weight = 6), AdvanceRecede(2), Swap(3)),
    "whole-worldline AdvanceRecede" => () -> (Displace(1.0), Reshape(3), OpenClose(2), AdvanceRecede(2; weight = 12), Swap(3; weight = 2)),
)

@testset "$name, Takahashi-Imada with the total force" for (i, (name, moves)) in enumerate(SETS)
    s = System(
        HarmonicTrap(1.0), HarmonicInteraction(κ); N = 1, M, β, L, dim = d, action = TakahashiImada(), seed = 90 + i,
        ensemble = GrandCanonical(μ; capacity),
    )
    mv = moves()
    N, C, T, Ev = ParticleNumber(s), Compressibility(s), ThermodynamicEnergy(s), VirialEnergy(s)
    thermalise!(s, mv; steps = 50_000)
    measure!(s, mv, (N, C, T, Ev); steps = 4_000_000, every = 10)
    @info "total force, grand canonical, $name" exact = exact.N N = estimate(N) exact_energy = exact.energy energy = estimate(T)
    @test agrees(estimate(N), exact.N)
    @test agrees(estimate(T), exact.energy)
    @test agrees(estimate(Ev), exact.energy)
    @test agrees(estimate(C), exact.compressibility)
    @test !agrees(estimate(N), primitive.N)
    @test PIMC.check_invariants(s)
end
