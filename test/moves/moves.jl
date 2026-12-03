using PIMC, Test
using PIMC: hard_core_radius, prepare_interaction, check_invariants

@testset "Every move runs and keeps beads in the box" begin
    s = System(OpticalLattice(4.0, lattice_angles(1)); N = 4, M = 20, β = 1.0, L = 4.0, seed = 1)
    for move in (Displace(1.0), Reshape(5), Permute(5))
        thermalise!(s, (move,); steps = 2_000)
        @test 0.0 <= acceptance_rate(move) <= 1.0
        @test all(abs.(positions(s)) .<= 2.0)
    end
end

@testset "Tuning only during thermalisation" begin
    s = System(HarmonicTrap(1.0); N = 2, M = 10, β = 1.0, L = 100.0, seed = 2)
    com, reshape = Displace(40.0), Reshape(9)
    measure!(s, (com, reshape), (); steps = 5_000)
    @test move_size(com) == 40.0
    @test move_size(reshape) == 9
    thermalise!(s, (com, reshape); steps = 5_000)
    @test move_size(com) < 40.0
    @test move_size(Permute(4)) == 4
end

@testset "Move weights select moves in proportion" begin
    s = System(HarmonicTrap(1.0); N = 2, M = 10, β = 1.0, L = 100.0, seed = 3)
    com, reshape = Displace(1.0), Reshape(3; weight = 3)
    measure!(s, (com, reshape), (); steps = 20_000)
    @test attempts(reshape) / attempts(com) ≈ 3 rtol = 0.1
end

# A hard core of a third of the thermal length √(2λτ), the largest the contact interaction
# accepts, in a dense gas: the moves propose overlapping beads, and every move must reject
# them, also when the pair sum stops at the first impossible link.
@testset "Hard core is never violated" begin
    U = ContactInteraction(2.8; rmax = 1.4, ngrid = 16)
    s = System(NoPotential(), U; N = 6, M = 10, β = 1.0, L = 3.0, λ = 0.5, seed = 4)
    a = hard_core_radius(prepare_interaction(U, 2, timestep(s), 0.5))
    for moves in ((Displace(0.5), Reshape(4), Permute(4)), worm_moves(s))
        G = PairDistance(s; nbins = 50)
        thermalise!(s, moves; steps = 2_000)
        measure!(s, moves, (G,); steps = 2_000)
        r, g = distribution(G)
        # r holds the bin centres: a bin lies inside the core when its upper edge does
        @test all(g[r .+ step(r) / 2 .<= a] .== 0)
        @test any(r .+ step(r) / 2 .<= a)
        @test check_invariants(s)
    end
end
