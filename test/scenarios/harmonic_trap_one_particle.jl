# One particle in a harmonic trap in one, two and three dimensions against the exact
# finite-M primitive-action energy.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))

@testset "Harmonic trap, one particle" begin
    β, M = 1.0, 10
    s = System(HarmonicTrap(1.0); N = 1, M, β, L = 200.0, dim = 2, λ = 0.5, seed = 1, initial_extent = 2.0)
    E, Ev = sample!(s, (Displace(1.0), Reshape(5)), (ThermodynamicEnergy(s), VirialEnergy(s)))
    exact = exact_energy_1(β, M, 2)
    @info "N=1" exact thermodynamic = estimate(E) virial = estimate(Ev)
    @test agrees(estimate(E), exact)
    @test agrees(estimate(Ev), exact)
end

@testset "Harmonic trap, one particle, $dim dimensions" for (dim, seed) in ((1, 41), (3, 43))
    β, M = 1.0, 10
    s = System(HarmonicTrap(1.0); N = 1, M, β, L = 200.0, dim, seed)
    E, Ev = sample!(s, canonical_moves(s), (ThermodynamicEnergy(s), VirialEnergy(s)))
    exact = exact_energy_1(β, M, dim)
    @info "N=1, dim=$dim" exact thermodynamic = estimate(E) virial = estimate(Ev)
    @test agrees(estimate(E), exact)
    @test agrees(estimate(Ev), exact)
end
