# Numerical validation of docs/derivations.md §12: the canonical worm moves leave the exact
# distribution invariant. OpenClose and AdvanceRecede are checked on the Z-sector energy and
# on the exact G-sector probability of one particle in a trap on a torus; Swap, the only move that
# changes the permutation here, on the exchange probability and energy of two bosons.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "stationarity.jl"))

@testset "$(nameof(T)) leaves the exact distribution invariant" for T in (OpenClose, AdvanceRecede, Swap)
    cases[T]()
end
