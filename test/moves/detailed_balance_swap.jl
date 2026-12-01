# Numerical validation of docs/derivations.md §6: Swap, including its Σ/Σ′ factor, leaves
# the exact distribution of two trapped bosons invariant, with and without a pair interaction.
using PIMC, Test
include(joinpath(@__DIR__, "..", "helpers", "stationarity.jl"))

@testset "Swap leaves the exact distribution invariant" begin
    cases[Swap]()
end
