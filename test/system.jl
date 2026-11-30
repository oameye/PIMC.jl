using PIMC, Test

@testset "Construction" begin
    lattice(r) = 8.0 * normalized_intensity(r, [2π * k / 4 for k in 0:3], 0.5)
    s = System(lattice; dim = 2, M = 100, N = 5, L = 4.0, T = 1.0)
    @test s.N == 5
    @test length(s.world) == 5
    @test all(size(p.r) == (100, 2) for p in s.world)

    s1 = System(r -> 8.0 * sin(π * r[1])^2; dim = 1)
    @test s1.N == 2
end

@testset "Beads stay inside the periodic box" begin
    s = System(r -> 0.0)
    updates = [(2, SingleCenterOfMass(s, 3.0)), (1, ReshapeLinear(s, 20)), (1, ReshapeSwapLinear(s, 20))]
    run!(s, 10_000, updates)
    @test all(all(abs.(p.r) .<= s.L) for p in s.world)
end

@testset "Every update can be applied" begin
    s = System(harmonic; dim = 2, N = 3, M = 20, L = 10.0)
    for u in (SingleCenterOfMass(s, 1.0), PolymerCenterOfMass(s, 1.0), ReshapeLinear(s, 5), ReshapeSwapLinear(s, 5))
        run!(s, 1_000, [(1, u)])
        @test 0.0 <= acceptance(u.counter_var.queue) <= 1.0
    end
end
