# Two bosons in a 2D harmonic trap against the exact finite-M primitive-action energy.
# Exchange lowers the energy by 7% at β = 1, so this exercises the permutation move.
using PIMC, Test, Random
include(joinpath(@__DIR__, "..", "helpers", "potentials.jl"))
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))

@testset "Harmonic trap, two bosons" begin
    β, M = 1.0, 10
    exact = exact_energy_2bosons(β, M, 2)
    Random.seed!(2)
    s = System(harmonic; dV = identity, dim = 2, λ = 0.5, M, N = 2, L = 100.0, T = 1 / β, length_measurement_cycle = 10)
    updates = [(1, PolymerCenterOfMass(s, 1.0)), (1, ReshapeLinear(s, 5)), (1, ReshapeSwapLinear(s, 5))]
    run!(s, 30_000, updates)
    e = Energy(s, 30_001)
    run!(s, 300_000, updates; Zmeasurements = ZMeasurement[e])
    thermo = binned_error(collect(skipmissing(e.energy[2])))
    @info "N=2 bosons" exact boltzmannons = exact_energy_2boltzmannons(β, M, 2) thermo
    @test abs(thermo[1] - exact) < 4 * thermo[2]
end
