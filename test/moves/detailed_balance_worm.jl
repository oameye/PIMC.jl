# Numerical validation of docs/derivations.md §12: the canonical worm moves leave the exact
# distribution invariant. OpenClose and AdvanceRecede are checked on the Z-sector energy and
# on the exact G-sector probability of one trapped particle; WormSwap, the only move that
# changes the permutation here, on the exchange probability and energy of two bosons.
using PIMC, Test
include(joinpath(@__DIR__, "..", "helpers", "stationarity.jl"))

@testset "$(nameof(T)) leaves the exact distribution invariant" for T in (OpenClose, AdvanceRecede, WormSwap)
    cases[T]()
end
