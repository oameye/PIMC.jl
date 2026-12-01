using PIMC, Test
using PIMC: measure!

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

@testset "VirialEnergy is checked against the system it measures" begin
    s = system()
    U = ContactInteraction2D(1.0; τ = 1.0 / 8, λ = 0.5, rmax = 1.0, ngrid = 16)
    c = System(HarmonicTrap(1.0), U; N = 2, M = 8, β = 1.0, L = 6.0, seed = 1, initial_extent = 2.0)
    @test_throws ArgumentError run!(c, (CenterOfMass(1.0),), 10, (VirialEnergy(s),))
end

@testset "A direct measure! on a mismatched system cannot write out of bounds" begin
    d = Density(system(); nbins = 4)
    s3 = System(HarmonicTrap(1.0); N = 2, M = 8, β = 1.0, L = 6.0, dim = 3, seed = 1, initial_extent = 2.0)
    @test_throws BoundsError measure!(d, s3)
    @test_throws BoundsError measure!(PermutationCycles(system()), system(N = 3))
end

@testset "VirialEnergy needs a confining potential" begin
    free = System(FreeSpace(); N = 2, M = 8, β = 1.0, L = 6.0, seed = 1)
    @test_throws ArgumentError VirialEnergy(free)
end

@testset "Results without samples throw" begin
    s = system()
    @test_throws ArgumentError estimate(Energy())
    @test_throws ArgumentError density(Density(s))
    @test_throws ArgumentError pair_distribution(PairCorrelation(s))
    @test_throws ArgumentError cycle_distribution(PermutationCycles(s))
end
