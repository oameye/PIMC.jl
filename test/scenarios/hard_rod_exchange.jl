# Exchange fraction of two hard rods on a ring, against the difference of the exact boson and
# fermion traces. The pair-product action is exact at finite M apart from negligible images.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))
include(joinpath(@__DIR__, "..", "helpers", "hard_rods.jl"))

@testset "Local moves sample exchanges of two hard rods on a ring" begin
    β, λ, a, L, M = 1.0, 0.5, 0.5, 4.0, 20
    s = System(NoPotential(), HardRodInteraction(a); N = 2, M, β, L, λ, dim = 1, seed = 86)
    cycles = PermutationCycles(s)
    sample!(s, canonical_moves(s), (cycles,); steps = 1_000_000)
    exact = hard_rod_pair_exchange(a, β, L; λ)
    @info "two hard rods on a ring, exchange probability" exact estimate = estimate(cycles)
    @test agrees(estimate(cycles), exact)
end
