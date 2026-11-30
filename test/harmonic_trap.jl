# Statistical regression tests against exact finite-M results for the primitive action.
# Non-interacting particles, so these test the kinetic/potential sampling and the
# permutation (swap) sampling, not the interaction propagator.
using PIMC, Test, Random

function sample_energies(; N, M, β, nsweeps, updates_for, seed)
    Random.seed!(seed)
    s = System(harmonic; dV = identity, dim = 2, λ = 0.5, M = M, N = N, L = 100.0,
        T = 1 / β, length_measurement_cycle = 10)
    updates = updates_for(s)
    run!(s, nsweeps ÷ 10, updates)                       # thermalisation
    e = Energy(s, nsweeps ÷ 10 + 1)
    run!(s, nsweeps, updates; Zmeasurements = ZMeasurement[e])
    E = collect(skipmissing(e.energy[N]))
    Ev = collect(skipmissing(e.energy_virial[N]))
    return binned_error(E), binned_error(Ev)
end

within(est, exact; nσ = 4) = abs(est[1] - exact) < nσ * est[2]

@testset "Harmonic trap, one particle" begin
    β, M = 1.0, 10
    exact = exact_energy_1(β, M, 2)
    thermo, virial = sample_energies(; N = 1, M, β, nsweeps = 300_000, seed = 1,
        updates_for = s -> [(1, SingleCenterOfMass(s, 1.0)), (1, ReshapeLinear(s, 5))])
    @info "N=1" exact thermo virial
    @test within(thermo, exact)
    @test within(virial, exact)
end

@testset "Harmonic trap, two bosons" begin
    β, M = 1.0, 10
    exact = exact_energy_2bosons(β, M, 2)
    thermo, virial = sample_energies(; N = 2, M, β, nsweeps = 300_000, seed = 2,
        updates_for = s -> [(1, PolymerCenterOfMass(s, 1.0)), (1, ReshapeLinear(s, 5)),
            (1, ReshapeSwapLinear(s, 5))])
    @info "N=2 bosons" exact boltzmannons = exact_energy_2boltzmannons(β, M, 2) thermo virial
    @test within(thermo, exact)
end
