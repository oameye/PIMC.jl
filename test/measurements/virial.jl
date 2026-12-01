using PIMC, Test

@testset "VirialEnergy requires a pair virial at construction" begin
    s = System(HarmonicTrap(1.0), HarmonicPair(0.5); N = 2, M = 8, β = 1.0, L = 6.0, seed = 1, initial_extent = 2.0)
    @test VirialEnergy(s) isa VirialEnergy
    β, M, λ = 1.0, 8, 0.5
    U = ContactInteraction2D(1.0; τ = β / M, λ, rmax = 1.0, ngrid = 16)
    c = System(HarmonicTrap(1.0), U; N = 2, M, β, L = 6.0, λ, seed = 1, initial_extent = 2.0)
    @test_throws ArgumentError VirialEnergy(c)
end
