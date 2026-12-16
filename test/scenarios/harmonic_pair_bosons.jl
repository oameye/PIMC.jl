# Two interacting bosons: the permutation move must carry the pair interaction of both new paths.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))

@testset "Harmonic pair interaction, bosons" begin
    β, M, κ = 1.0, 10, 2.0
    s = System(HarmonicTrap(1.0), HarmonicInteraction(κ); N = 2, M, β, L = 200.0, dim = 2, λ = 0.5, seed = 4, initial_extent = 2.0)
    moves = (Displace(1.0), Reshape(5), Permute(5))
    E, Ev, G, C = sample!(s, moves, (ThermodynamicEnergy(s), VirialEnergy(s), PairDistance(s), PermutationCycles(s)))
    exact = exact_energy_2(β, M, 2; κ, bosons = true)
    @info "κ=$κ bosons" exact thermodynamic = estimate(E) virial = estimate(Ev) r2 = estimate(G) exact_r2 = exact_pair_r2(β, M, 2; κ, bosons = true) exchange = estimate(C) exact_exchange = exchange_probability(β, M, 2, κ)
    @test agrees(estimate(E), exact)
    @test agrees(estimate(Ev), exact)
    @test agrees(estimate(G), exact_pair_r2(β, M, 2; κ, bosons = true))
    @test agrees(estimate(C), exchange_probability(β, M, 2, κ))
end
