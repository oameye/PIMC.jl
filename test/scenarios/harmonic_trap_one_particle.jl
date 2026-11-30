# One particle in a 2D harmonic trap against the exact finite-M primitive-action energy.
using PIMC, Test, Random
include(joinpath(@__DIR__, "..", "helpers", "potentials.jl"))
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))

@testset "Harmonic trap, one particle" begin
    β, M = 1.0, 10
    exact = exact_energy_1(β, M, 2)
    Random.seed!(1)
    s = System(harmonic; dV = identity, dim = 2, λ = 0.5, M, N = 1, L = 100.0, T = 1 / β, length_measurement_cycle = 10)
    updates = [(1, SingleCenterOfMass(s, 1.0)), (1, ReshapeLinear(s, 5))]
    run!(s, 30_000, updates)
    e = Energy(s, 30_001)
    run!(s, 300_000, updates; Zmeasurements = ZMeasurement[e])
    thermo = binned_error(collect(skipmissing(e.energy[1])))
    virial = binned_error(collect(skipmissing(e.energy_virial[1])))
    @info "N=1" exact thermo virial
    @test abs(thermo[1] - exact) < 4 * thermo[2]
    @test abs(virial[1] - exact) < 4 * virial[2]
end
