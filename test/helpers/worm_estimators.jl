# Replica runs and comparisons shared by the files test/observables/worm_estimators_*.jl: the
# G-sector estimators of chains whose Close is bounded (docs/derivations.md §12.5), so that the
# replica spread is an error bar.
using PIMC, Test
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
