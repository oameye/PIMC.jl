using PathIntegralMonteCarlo, Test

@testset "Move and driver arguments are validated" begin
    @test_throws ArgumentError Displace(0.0)
    @test_throws ArgumentError Displace(Inf)
    @test_throws ArgumentError Reshape(1)
    @test_throws ArgumentError Permute(1)
    s = System(HarmonicTrap(1.0); N = 2, M = 8, β = 1.0, L = 12.0, seed = 1, initial_extent = 2.0)
    moves = (Displace(1.0), Reshape(4))
    @test_throws ArgumentError thermalise!(s, moves; steps = -1)
    @test_throws ArgumentError measure!(s, moves, (); steps = -1)
    @test_throws ArgumentError measure!(s, moves, (); steps = 10, every = 0)
    @test_throws ArgumentError Reshape(4; weight = 0)
    @test_throws ArgumentError Displace(1.0; weight = Inf)
    @test_throws ArgumentError measure!(s, (), (); steps = 10)
    @test_throws ArgumentError System(HarmonicTrap(1.0); N = 2, M = 8, β = Inf, L = 12.0)
    @test_throws ArgumentError System(HarmonicTrap(1.0); N = 2, M = 8, β = 1.0, L = Inf)
    @test_throws ArgumentError PathIntegralMonteCarlo.prepare_interaction(ContactInteraction(1.0; rmax = 1.0), 2, -0.1, 0.5)
    @test_throws ArgumentError PathIntegralMonteCarlo.prepare_interaction(ContactInteraction(1.0; rmax = 1.0), 3, 0.1, 0.5)
    @test_throws ArgumentError ContactInteraction(1.0; rmax = 1.0, rtol = -1.0)
    @test_throws ArgumentError HarmonicTrap(NaN)
    @test_throws ArgumentError HarmonicInteraction(NaN)
    @test_throws ArgumentError OpticalLattice(NaN, lattice_angles(1))
    @test_throws ArgumentError OpticalLattice(1.0, lattice_angles(1); scale = Inf)
end

@testset "Default move sets are sized from the system" begin
    s = System(HarmonicTrap(1.0); N = 3, β = 2.0, τ = 0.125, L = 20.0, seed = 1)
    displace, reshape, permute = canonical_moves(s)
    @test displace isa Displace && reshape isa Reshape && permute isa Permute
    @test move_size(displace) ≈ sqrt(2 * 0.5 * 2.0)
    @test move_size(reshape) == 4 && move_size(permute) == 4
    @test worm_moves(s) isa Tuple{Displace, Reshape, OpenClose, AdvanceRecede, Swap}
    # max(1, M/2) attempts of each window move per displacement: M = 16, 10 and 3
    for (M, ratio) in ((16, 8.0), (10, 5.0), (3, 1.5))
        t = System(HarmonicTrap(1.0); N = 3, M, β = 2.0, L = 20.0, seed = 1)
        run = canonical_moves(t)
        measure!(t, run, (); steps = 40_000)
        @test attempts(run[2]) / attempts(run[1]) ≈ ratio rtol = 0.1
        @test attempts(run[3]) / attempts(run[1]) ≈ ratio rtol = 0.1
    end
    # the worm set weights its window moves the same way; Displace, Reshape and OpenClose act
    # in both sectors, so their attempts compare whatever the time spent in each. The largest
    # gap is half the worldline in a confining potential and all of it but one link otherwise
    worm = worm_moves(s)
    @test move_size(worm[3]) == 8 && move_size(worm[4]) == 4 && move_size(worm[5]) == 4
    for V in (NoPotential(), OpticalLattice(4.0, lattice_angles(1)))
        @test move_size(worm_moves(System(V; N = 3, M = 16, β = 2.0, L = 4.0, seed = 1))[3]) == 15
    end
    measure!(s, worm, (); steps = 40_000)
    @test attempts(worm[3]) / attempts(worm[2]) ≈ 1 rtol = 0.1
    @test attempts(worm[2]) / attempts(worm[1]) ≈ 8 rtol = 0.1
    # every call builds fresh moves, so two systems never share counters
    @test canonical_moves(s)[1] !== canonical_moves(s)[1]
    small = System(HarmonicTrap(1.0); N = 1, M = 3, β = 1.0, L = 20.0, seed = 1)
    @test move_size(canonical_moves(small)[2]) == 2
    thermalise!(small, canonical_moves(small); steps = 100)
    thermalise!(s, worm_moves(s); steps = 2_000)
    @test PathIntegralMonteCarlo.check_invariants(s)
end
