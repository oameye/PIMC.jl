using PathIntegralMonteCarlo, Test
using PathIntegralMonteCarlo: check_invariants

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

# The scattering length exp(-2π/g0) of g0 = 3 is 0.12, a core that free beads at this
# density would enter with 45·5·πa²/L² = 0.8 bead pairs per configuration (L = 3.6 is just
# above the 8√σ that a pair propagator needs at σ = 0.2): the two closest
# beads of different particles on one slice over the run are never inside it, for canonical
# and worm moves alike, also when the pair sum stops at the first impossible link.
@testset "Hard core is never violated, $name" for (name, build) in (
        ("canonical moves", s -> (Displace(0.5), Reshape(4), Permute(4))),
        ("worm moves", worm_moves),
    )
    g0, L = 3.0, 3.6
    a = exp(-2π / g0)
    s = System(NoPotential(), ContactInteraction(g0; rmax = 1.4, ngrid = 16); N = 10, M = 5, β = 1.0, L, λ = 0.5, seed = 4)
    moves = build(s)
    thermalise!(s, moves; steps = 2_000)
    closest = Inf
    for _ in 1:200
        measure!(s, moves, (); steps = 10)
        to_sector!(s, moves, Sector.Z)
        r = positions(s)
        for j in axes(r, 2), p in axes(r, 3), q in (p + 1):size(r, 3)
            Δ = r[:, j, p] .- r[:, j, q]
            closest = min(closest, sqrt(sum((Δ .- L .* round.(Δ ./ L)) .^ 2)))
        end
    end
    @test closest >= a
    @test check_invariants(s)
end
