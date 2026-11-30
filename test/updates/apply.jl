using PIMC, Test
include(joinpath(@__DIR__, "..", "helpers", "potentials.jl"))

@testset "Every update can be applied" begin
    s = System(harmonic; dim = 2, N = 3, M = 20, L = 10.0)
    for u in (SingleCenterOfMass(s, 1.0), PolymerCenterOfMass(s, 1.0), ReshapeLinear(s, 5), ReshapeSwapLinear(s, 5))
        run!(s, 1_000, [(1, u)])
        @test 0.0 <= acceptance(u.counter_var.queue) <= 1.0
    end
end
