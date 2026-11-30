using PIMC, Test

@testset "Beads stay inside the periodic box" begin
    s = System(r -> 0.0)
    updates = [(2, SingleCenterOfMass(s, 3.0)), (1, ReshapeLinear(s, 20)), (1, ReshapeSwapLinear(s, 20))]
    run!(s, 10_000, updates)
    @test all(all(abs.(p.r) .<= s.L) for p in s.world)
end
