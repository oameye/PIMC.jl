# Numerical validation of docs/derivations.md §6: Permute, including its Σ/Σ′ factor, leaves
# the exact distribution of two trapped bosons invariant, with and without a pair interaction.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "stationarity.jl"))

@testset "Permute leaves the exact distribution invariant" begin
    cases[Permute]()
end
