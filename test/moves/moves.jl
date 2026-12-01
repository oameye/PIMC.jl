using PIMC, Test
using PIMC: hardcore_radius

@testset "Every move runs and keeps beads in the box" begin
    s = System(OpticalLattice(4.0, IntegerLattice.Square); N = 4, M = 20, β = 1.0, L = 2.0, seed = 1)
    for move in (CenterOfMass(1.0), Reshape(5), Swap(5))
        thermalise!(s, (move,), 2_000)
        @test 0.0 <= acceptance_ratio(move) <= 1.0
        @test all(abs.(positions(s)) .<= 2.0)
    end
end

@testset "Tuning only during thermalisation" begin
    s = System(HarmonicTrap(1.0); N = 2, M = 10, β = 1.0, L = 50.0, seed = 2)
    com, reshape = CenterOfMass(40.0), Reshape(9)
    run!(s, (com, reshape), 5_000, ())
    @test move_size(com) == 40.0
    @test move_size(reshape) == 9
    thermalise!(s, (com, reshape), 5_000)
    @test move_size(com) < 40.0
    @test move_size(Swap(4)) == 4
end

@testset "Move weights select moves in proportion" begin
    s = System(HarmonicTrap(1.0); N = 2, M = 10, β = 1.0, L = 50.0, seed = 3)
    com, reshape = CenterOfMass(1.0), Reshape(3)
    run!(s, (com, reshape), 20_000, (); weights = (1.0, 3.0))
    @test attempts(reshape) / attempts(com) ≈ 3 rtol = 0.1
end

@testset "Hard core is never violated" begin
    U = ContactInteraction2D(1.0; τ = 0.05, λ = 0.5, rmax = 3.0, ngrid = 16)
    s = System(FreeSpace(), U; N = 6, M = 20, β = 1.0, L = 1.5, λ = 0.5, seed = 4)
    G = PairCorrelation(s; nbins = 50)
    thermalise!(s, (CenterOfMass(0.5), Reshape(4), Swap(4)), 2_000)
    run!(s, (CenterOfMass(0.5), Reshape(4), Swap(4)), 2_000, (G,))
    r, g = pair_distribution(G)
    @test all(g[r .< hardcore_radius(U) - step(r)] .== 0)
end
