# Two bosons in a 2D harmonic trap. Exchange lowers the energy by 7% at β = 1 and the
# exchanged permutation has probability 0.176, so this checks the permutation move's weights.
using PIMC, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))

@testset "Harmonic trap, two bosons" begin
    β, M = 1.0, 10
    s = System(HarmonicTrap(1.0); N = 2, M, β, L = 200.0, dim = 2, λ = 0.5, seed = 2, initial_extent = 2.0)
    E, Ev, C = sample!(s, (Displace(1.0), Reshape(5), Permute(5)), (ThermodynamicEnergy(s), VirialEnergy(s), PermutationCycles(s)))
    exact = exact_energy_2bosons(β, M, 2)
    @info "N=2 bosons" exact thermodynamic = estimate(E) virial = estimate(Ev) exchange = estimate(C) exact_exchange = exchange_probability(β, M, 2)
    @test agrees(estimate(E), exact)
    @test agrees(estimate(Ev), exact)
    @test agrees(estimate(C), exchange_probability(β, M, 2))
end
