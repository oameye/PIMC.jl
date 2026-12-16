# Replica runs and comparisons shared by the files test/observables/worm_estimators_*.jl: the
# G-sector estimators of chains whose Close is bounded (docs/derivations.md §12.5), so that the
# replica spread is an error bar.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "references.jl"))
include(joinpath(@__DIR__, "worm_references.jl"))

"""
Replica matrix of the G-sector estimators of the chains `build(seed)` with the moves
`moves(s)`: per row G(k, gτ) for the rows of `momenta` at `nmax` and g = 1..m̄ (momenta first),
then the condensate fraction and its in-chain error when `condensate`, then n(r) over
`nbins` bins when `nbins > 0`, and last the in-chain errors of G(k, gτ), in the order of its
values. G and n(r) regrow `regrowths` candidates of each end.
"""
function estimator_replicas(
        build, moves, seeds; nmax = 0, momenta = MomentumShells(), condensate = false, nbins = 0, regrowths = 4, thermalisation = 0, steps = 400_000,
    )
    return replicas(seeds) do seed
        s = build(seed)
        mv = moves(s)
        thermalisation > 0 && thermalise!(s, mv; steps = thermalisation)
        measure!(s, mv, (); steps = 20_000)
        G = GreensFunction(s, mv, momenta; nmax, regrowths)
        observables = condensate ? (G, CondensateFraction(s, mv)) : (G,)
        n = OneBodyDensityMatrix(s, mv; nbins = max(nbins, 1), regrowths)
        nbins > 0 && (observables = (observables..., n))
        measure!(s, mv, observables; steps, every = 5)
        e = distribution(G)
        row = vec(e.mean)
        if condensate
            f = estimate(observables[2])
            append!(row, (f.mean, f.error))
        end
        nbins > 0 && append!(row, distribution(n).mean)
        append!(row, vec(e.error))
    end
end

# Each test compares tens of columns, each with an error from 24 replicas: a deviation
# follows Student's t with 23 degrees of freedom, and five errors are allowed (`vanishes`).
function compare(name, x, exact)
    pulls = (replica_estimates(x)[1] .- exact) ./ replica_estimates(x)[2]
    @info "G-sector estimators, $name" exact = repr(round.(exact; sigdigits = 4)) pulls = repr(round.(pulls; digits = 2))
    @test vanishes(x, exact)
    return nothing
end

# The in-chain errors of G(k, gτ), the last columns of the replica matrix: replica r
# contributes the pull (value - exact)/error of point mod1(r, P) of the P points, chosen by
# its index before anything is sampled, so that the pulls of different replicas are
# independent. With errors that hold the mean square pull is χ²₂₄/24, between 0.25 and 2.5
# but once in 10⁴; errors that ignore the autocorrelation give a larger one.
function compare_errors(name, x, exact)
    P = length(exact)
    first_error = size(x, 2) - P
    pulls = [(x[r, mod1(r, P)] - exact[mod1(r, P)]) / x[r, first_error + mod1(r, P)] for r in axes(x, 1)]
    χ² = sum(abs2, pulls) / length(pulls)
    @info "G-sector estimators, $name, mean square pull of the in-chain errors of G" χ²
    @test 0.25 < χ² < 2.5
    return nothing
end

seeds(base) = base .+ (1:24)

# In two dimensions and with three bosons there is no exact interacting G(k, gτ) or n(r) at
# hand: there both agree with the estimators of the stored ends (regrowths = 0). The two come
# from independent replicas and both are unbiased, so the difference of their replica means has
# zero mean, with the errors of the two added in quadrature. At the gap M - 1 the links of the
# two ends lie on one slice and couple through the pair action, so the stored ends are used
# there.
function test_end_regrowth(name, U, L, base, steps)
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
    return nothing
end
