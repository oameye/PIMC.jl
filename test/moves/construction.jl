using PIMC, Test

@testset "Move and driver arguments are validated" begin
    @test_throws ArgumentError CenterOfMass(0.0)
    @test_throws ArgumentError CenterOfMass(Inf)
    @test_throws ArgumentError Reshape(1)
    @test_throws ArgumentError Swap(1)
    s = System(HarmonicTrap(1.0); N = 2, M = 8, β = 1.0, L = 6.0, seed = 1, initial_extent = 2.0)
    moves = (CenterOfMass(1.0), Reshape(4))
    @test_throws ArgumentError thermalise!(s, moves, -1)
    @test_throws ArgumentError run!(s, moves, -1, ())
    @test_throws ArgumentError run!(s, moves, 10, (); every = 0)
    @test_throws ArgumentError run!(s, moves, 10, (); weights = (1.0,))
    @test_throws ArgumentError run!(s, (), 10, ())
    @test_throws ArgumentError System(HarmonicTrap(1.0); N = 2, M = 8, β = Inf, L = 6.0)
    @test_throws ArgumentError System(HarmonicTrap(1.0); N = 2, M = 8, β = 1.0, L = Inf)
    @test_throws ArgumentError PIMC.prepare_interaction(ContactInteraction2D(1.0; rmax = 1.0), 2, -0.1, 0.5)
    @test_throws ArgumentError PIMC.prepare_interaction(ContactInteraction2D(1.0; rmax = 1.0), 3, 0.1, 0.5)
    @test_throws ArgumentError ContactInteraction2D(1.0; rmax = 1.0, rtol = -1.0)
    @test_throws ArgumentError HarmonicTrap(NaN)
    @test_throws ArgumentError HarmonicPair(NaN)
    @test_throws ArgumentError OpticalLattice(NaN, IntegerLattice.Square)
    @test_throws ArgumentError OpticalLattice(1.0, IntegerLattice.Square; scale = Inf)
end
