# End regrowth of G(k, gτ) and n(r) of three bosons in two dimensions with a contact
# interaction (docs/derivations.md §12.7), against the estimators of the stored ends
# (`test_end_regrowth` in test/helpers/worm_estimators.jl). Without the pair weights the
# interaction is off by 8 errors at the 4·10⁵ steps used here, which it keeps. It gives candidates
# inside the hard core, of weight zero; its box is the smallest a pair propagator takes at this
# τ, L = 8√(2λτ) = 4.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "worm_estimators.jl"))

@testset "End regrowth of G(k, gτ) and n(r) agrees with the stored ends, contact interaction" begin
    test_end_regrowth("contact interaction", ContactInteraction(3.0; rmax = 1.2, ngrid = 32), 4.0, 42_000, 400_000)
end
