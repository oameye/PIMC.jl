# The virial energy under the Takahashi-Imada action with a pair potential, where the squared
# total force of a slice adds the scaling derivative with the Hessian of the trap and the pair
# Hessian (docs/derivations.md §17), against the exact finite-M energy of bosons in a trap with
# a harmonic pair potential and against the thermodynamic energy of the same chain. The time
# step is as large as the period of the stiffest mode, where the force term is of the order of
# the potential term, so that a term of the estimator left out shows.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))

const β, M, κ = 4.0, 4, 2.0

build(N, seed) = System(HarmonicTrap(1.0), HarmonicInteraction(κ); N, M, β, L = 200.0, action = TakahashiImada(), seed, initial_extent = 2.0)

# Both estimators have the same expectation. They are measured on one chain, so their
# difference is compared with the errors added in quadrature, which overstates its error only
# when the two are positively correlated. The comparisons with the exact energy do not rely on it.
function compare(E, Ev, exact, label)
    @info "total force, virial energy, $label" exact thermodynamic = estimate(E) virial = estimate(Ev)
    @test agrees(estimate(E), exact)
    @test agrees(estimate(Ev), exact)
    return @test agrees((first(estimate(E)) - first(estimate(Ev)), hypot(estimate(E).error, estimate(Ev).error)), 0.0)
end

@testset "Three bosons, canonical moves" begin
    s = build(3, 81)
    E, Ev = sample!(s, (Displace(1.0), Reshape(3), Permute(3)), (ThermodynamicEnergy(s), VirialEnergy(s)); steps = 1_500_000)
    compare(E, Ev, first(ti_pair_bosons(β, M, 2, 3; κ)), "three bosons")
end

@testset "Two bosons" begin
    s = build(2, 82)
    E, Ev = sample!(s, (Displace(1.0), Reshape(3), Permute(3)), (ThermodynamicEnergy(s), VirialEnergy(s)); steps = 1_500_000)
    compare(E, Ev, first(ti_pair_bosons(β, M, 2, 2; κ)), "two bosons")
end

# The worm moves take beads out of the slices; the estimator is measured on closed configurations.
@testset "Three bosons, worm moves" begin
    s = build(3, 83)
    moves = (Displace(1.0), Reshape(3), OpenClose(3; sector_weight = 0.3), AdvanceRecede(2), Swap(2))
    E, Ev = sample!(s, moves, (ThermodynamicEnergy(s), VirialEnergy(s)); thermalisation = 50_000, steps = 3_000_000)
    compare(E, Ev, first(ti_pair_bosons(β, M, 2, 3; κ)), "three bosons, worm")
    @test PathIntegralMonteCarlo.check_invariants(s)
end
