using PIMC, Test

system(; N = 2, M = 8, L = 6.0) = System(HarmonicTrap(1.0); N, M, β = 1.0, L, seed = 1, initial_extent = 2.0)

@testset "Measurements reject a system of another shape" begin
    s, moves = system(), (CenterOfMass(1.0), Reshape(4))
    @test run!(s, moves, 10, (Density(s), PairCorrelation(s), PermutationCycles(s))) === s
    @test_throws ArgumentError run!(system(M = 10), moves, 10, (Density(s),))
    @test_throws ArgumentError run!(system(L = 5.0), moves, 10, (Density(s),))
    @test_throws ArgumentError run!(system(N = 3), moves, 10, (PermutationCycles(s),))
    @test_throws ArgumentError run!(system(N = 1), moves, 10, (PairCorrelation(s),))
end

@testset "PairCorrelation arguments are validated" begin
    s = system()
    @test_throws ArgumentError PairCorrelation(s; nbins = 0)
    @test_throws ArgumentError PairCorrelation(s; rmax = 0.0)
    @test_throws ArgumentError PairCorrelation(system(N = 1))
end
