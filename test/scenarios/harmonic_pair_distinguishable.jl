# Two particles in a 2D harmonic trap with a harmonic pair interaction κ r²/2 and no
# permutation move, i.e. distinguishable particles. Interactions shrink ⟨r₁₂²⟩ fourfold at κ = 2.
using PIMC, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))

@testset "Harmonic pair interaction, distinguishable" begin
    β, M, κ = 1.0, 10, 2.0
    s = System(HarmonicTrap(1.0), HarmonicInteraction(κ); N = 2, M, β, L = 200.0, dim = 2, λ = 0.5, seed = 3, initial_extent = 2.0)
    E, Ev, G = sample!(s, (Displace(1.0), Reshape(5)), (ThermodynamicEnergy(s), VirialEnergy(s), PairDistance(s)))
    exact = exact_energy_2(β, M, 2; κ, bosons = false)
    exact_r2 = exact_pair_r2(β, M, 2; κ, bosons = false)
    @info "κ=$κ distinguishable" exact thermodynamic = estimate(E) virial = estimate(Ev) exact_r2 r2 = estimate(G)
    @test agrees(estimate(E), exact)
    @test agrees(estimate(Ev), exact)
    @test agrees(estimate(G), exact_r2)
end
