# End regrowth of G(k, gτ) and n(r) with a pair interaction (docs/derivations.md §12.7): in two
# dimensions and with three bosons there is no exact interacting value at hand, so the regrown
# estimates are compared with those of the stored ends (test/helpers/worm_estimators.jl).
using PIMC, Test
include(joinpath(@__DIR__, "..", "helpers", "worm_estimators.jl"))

# In two dimensions and with three bosons there is no exact interacting G(k, gτ) or n(r) at
# hand: there both agree with the estimators of the stored ends (regrowths = 0). The two come
# from independent replicas and both are unbiased, so the difference of their replica means has
# zero mean, with the errors of the two added in quadrature. The strong harmonic attraction
# makes the pair weights matter: without them, at the 10⁵ steps used for it the largest
# deviation over the values is 28 errors, and over the bins of n(r) 9. Without them the contact
# interaction is off by 8 errors at 4·10⁵ steps, which it keeps. The contact
# interaction gives candidates inside the hard core, of weight zero; its box is the smallest a
# pair propagator takes at this τ, L = 8√(2λτ) = 4. At the gap M - 1 the links of the two ends lie on one slice and couple
# through the pair action, so the stored ends are used there.
@testset "End regrowth of G(k, gτ) and n(r) agrees with the stored ends, $name" for (name, U, L, base, steps) in
    (("harmonic attraction", HarmonicInteraction(10.0), 2.5, 38_000, 100_000), ("contact interaction", ContactInteraction(3.0; rmax = 1.2, ngrid = 32), 4.0, 42_000, 400_000))
    β, M, λ, nbins, nmax = 1.0, 4, 0.5, 10, 2
    shells, columns = 4, 4 * (M - 1) # |n|² = 0, 1, 2, 4 at the gaps g = 1..M - 1
    build(seed) = System(NoPotential(), U; N = 3, M, β, L, λ, dim = 2, seed)
    moves(s) = (OpenClose(M - 1; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))
    values = 1:(columns + nbins)
    regrown = estimator_replicas(build, moves, seeds(base); nmax, nbins, steps)[:, values]
    stored = estimator_replicas(build, moves, seeds(base + 1_000); nmax, nbins, regrowths = 0, steps)[:, values]
    compare("$name, regrown - stored", regrown .- stored, zeros(length(values)))
    # The regrowth lowers the variance pooled over the bins of n(r), by 4.5 to 12 here, and over
    # the values of G at k ≠ 0 and g ≤ M - 2, by 3.6 to 4.3. A ratio of two variances from 24
    # replicas each is the true one over an F(23, 23) variable, which exceeds 3.4 with
    # probability 3·10⁻³, so a pooled ratio falls below one only if the regrowth did not help.
    # Each value alone would not do: the smallest of their ratios is 1.6, which F(23, 23)
    # exceeds with probability 0.13.
    pooled(x, j) = sum(abs2, last(replica_estimates(x[:, j])))
    density, regrown_G = (columns + 1):(columns + nbins), [(g - 1) * shells + i for g in 1:(M - 2) for i in 2:shells]
    @info "$name, pooled variance ratios of the end regrowth" density = pooled(stored, density) / pooled(regrown, density) G = pooled(stored, regrown_G) / pooled(regrown, regrown_G)
    @test pooled(stored, density) > pooled(regrown, density)
    @test pooled(stored, regrown_G) > pooled(regrown, regrown_G)
end

