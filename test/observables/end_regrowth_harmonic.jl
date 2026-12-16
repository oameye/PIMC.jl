# End regrowth of G(k, gτ) and n(r) of three bosons in two dimensions with a harmonic pair
# attraction (docs/derivations.md §12.7), against the estimators of the stored ends
# (`test_end_regrowth` in test/helpers/worm_estimators.jl). The strong attraction makes the pair
# weights matter: without them, at the 10⁵ steps used here the largest deviation over the values
# is 28 errors, and over the bins of n(r) 9.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "worm_estimators.jl"))

@testset "End regrowth of G(k, gτ) and n(r) agrees with the stored ends, harmonic attraction" begin
    test_end_regrowth("harmonic attraction", HarmonicInteraction(10.0), 2.5, 38_000, 100_000)
end
