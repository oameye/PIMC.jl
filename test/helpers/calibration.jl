# Calibration of error bars. A pull is (estimate - exact)/error. If the reported errors are
# right, the pulls of independent runs have zero mean and unit variance, so their sum of
# squares over K runs is a χ² variable with K degrees of freedom.
using PIMC

"""
    estimates(build, moves, observables; seeds, thermalisation, steps, every = 10)

Estimates of independent chains. For every seed, `build(seed)` makes a system, `moves(s)`
its moves and `observables(s)` a tuple of observables. Returns one vector of
`(; mean, error, effective_samples)` per observable, one entry per seed.
"""
function estimates(build, moves, observables; seeds, thermalisation, steps, every = 10)
    runs = map(seeds) do seed
        s = build(seed)
        m, o = moves(s), observables(s)
        thermalise!(s, m; steps = thermalisation)
        measure!(s, m, o; steps, every)
        return map(estimate, o)
    end
    return [getindex.(runs, i) for i in eachindex(first(runs))]
end

"""Pulls (mean - exact)/error of a vector of estimates."""
pulls(e, exact) = [(x.mean - exact) / x.error for x in e]

pull_variance(p) = sum(abs2, p) / length(p)
pull_mean(p) = sum(p) / length(p)

# Quantile of χ²_K/K at z standard normal deviations (Wilson and Hilferty).
chi2_per_dof(K, z) = (1 - 2 / 9K + z * sqrt(2 / 9K))^3

"""
    variance_interval(K; tolerance = 0.12, z = 3.72)

Acceptance interval for the mean squared pull of `K` independent runs. Errors that are right
to within the relative `tolerance` have a pull variance between (1 + tolerance)^-2 and
(1 - tolerance)^-2; the interval extends those two values by the χ²_K quantiles at `z`
normal deviations, so a calibrated estimator fails with probability 2·10⁻⁴ at the default.

The tolerance covers what the blocking estimate does by construction: it takes the largest
standard error over its levels, which overstates the error of an uncorrelated series by
about 7 %, and it rests on as few as 32 blocks, which widens the pulls like a Student t.
"""
variance_interval(K; tolerance = 0.12, z = 3.72) =
    (chi2_per_dof(K, -z) / (1 + tolerance)^2, chi2_per_dof(K, z) / (1 - tolerance)^2)

"""`true` when the mean squared pull lies in the [`variance_interval`](@ref) of its count."""
function calibrated(p; kwargs...)
    lo, hi = variance_interval(length(p); kwargs...)
    return lo < pull_variance(p) < hi
end

"""`true` when the mean pull is within `z` standard errors of zero, taking unit variance."""
unbiased(p; z = 3.72) = abs(pull_mean(p)) < z / sqrt(length(p))
