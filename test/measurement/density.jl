using PIMC, Test

@testset "Density integrates to the particle number" begin
    s = System(r -> 8.0 * sin(π * r[1])^2)
    updates = [(2, SingleCenterOfMass(s, 3.0)), (1, ReshapeLinear(s, 20)), (1, ReshapeSwapLinear(s, 20))]
    d = Density(s)
    run!(s, 10_000, updates; Zmeasurements = ZMeasurement[d])
    @test sum(d.dens) / d.ndata ≈ s.N atol = 1.0e-2
end
