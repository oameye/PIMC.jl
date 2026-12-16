# Comparisons with exact values, and the calibration of error bars. A pull is
# (estimate - exact)/error. If the reported errors are right, the pulls of independent runs
# have zero mean and unit variance, so their sum of squares over K runs is a χ² variable
# with K degrees of freedom.
#
# Every comparison of an estimate with an exact value goes through `agrees`. When the suite
# runs as a whole, `agrees` records its pull, and test/runtests.jl tests the pulls of all
# files together with `test_recorded_pulls`
# (docs/architecture/decisions/0036-combined-pull-test.md).
using PathIntegralMonteCarlo
using SpecialFunctions: erfc, gamma_inc_inv
using Test: Test

"""
    agrees(est, exact; nσ = 4) -> Bool

`true` when an estimate `(value, error)` lies within `nσ` standard errors of `exact`.

When the environment variable `PIMC_TEST_PULLS` names a directory, an agreeing comparison
also records its pull there ([`record_pull`](@ref)). A comparison that fails is not
recorded: it fails the suite by itself, and `!agrees(est, wrong)`, which passes only when
the estimate is far from the wrong value, never adds a pull.
"""
function agrees(est, exact; nσ = 4)
    agreed = abs(est[1] - exact) < nσ * est[2]
    agreed && record_pull(est, (est[1] - exact) / est[2], nσ)
    return agreed
end

pulls_directory() = get(ENV, "PIMC_TEST_PULLS", "")

"""
Whether the error of `est` is in the calibrated regime of `estimate`: at least 200
effective samples (docs/architecture/decisions/0024-effective-sample-size.md). An estimate
that does not state its effective sample size, such as a mean over replicas, whose pull
follows Student's t, is not.
"""
converged(est) = hasproperty(est, :effective_samples) && est.effective_samples >= 200

"""
    record_pull(est, pull, nσ)

Appends one line to `\$(getpid()).tsv` in [`pulls_directory`](@ref): the test file, the
innermost test set, `nσ`, the pull, whether the error is [`converged`](@ref), and the test
set's description. Each worker process writes its own file, so no two writers share one.
Comparisons in one test set are read as coming from one chain.
"""
function record_pull(est, pull, nσ)
    dir = pulls_directory()
    isempty(dir) && return nothing
    testset = Test.get_testset()
    description = replace(string(hasproperty(testset, :description) ? testset.description : ""), r"[\t\n]" => " ")
    open(joinpath(dir, "$(getpid()).tsv"), "a") do io
        println(io, join((nameof(@__MODULE__), objectid(testset), nσ, pull, converged(est), description), '\t'))
    end
    return nothing
end

"""
    recorded_pulls(dir) -> Vector

The records of [`record_pull`](@ref) in `dir`, as named tuples `(; file, chain, nσ, pull,
converged, description)`, in the order of the comparisons within each file. `chain` names
the test set within its worker process.
"""
function recorded_pulls(dir)
    records = @NamedTuple{file::String, chain::String, nσ::Float64, pull::Float64, converged::Bool, description::String}[]
    for name in sort(readdir(dir))
        for line in eachline(joinpath(dir, name))
            mod, set, nσ, pull, conv, description = split(line, '\t'; limit = 6)
            file = replace(mod, r"^##" => "", r"#\d+$" => "")
            push!(records, (; file, chain = "$name:$set", nσ = parse(Float64, nσ), pull = parse(Float64, pull), converged = parse(Bool, conv), description))
        end
    end
    return records
end

"""
The first comparison with a [`converged`](@ref) error of every test set. Observables of one
chain are correlated (thermodynamic and virial energy, energy and exchange fraction), so one
pull per test set enters the combined test; the choice does not look at the pulls.
"""
function independent_pulls(records)
    seen = Set{String}()
    return filter(records) do r
        r.converged && !(r.chain in seen) && (push!(seen, r.chain); true)
    end
end

"""
False-failure bound of a suite whose comparisons are the `records`, with calibrated errors
and whatever the correlations: the normal tail beyond `nσ` of every converged comparison,
and the two tests of [`test_recorded_pulls`](@ref), the χ² test and the mean, both
two-sided at `z` normal deviations. Comparisons without a converged error have heavier
tails and are counted apart.
"""
false_failure_bound(records; z = 3.72) = sum((erfc(r.nσ / √2) for r in records if r.converged); init = 0.0) + 2 * erfc(z / √2)

"""
    test_recorded_pulls(dir)

The combined test over the pulls that [`agrees`](@ref) recorded in `dir`, one pull per test
set ([`independent_pulls`](@ref)). Their mean squared pull must lie in the
[`variance_interval`](@ref): its upper end detects errors that are too small overall, its
lower end errors that are too large overall, which hide a bias from every comparison. The
blocked error, the largest over the binning levels, overstates the true one on the long runs
of the suite by about 5 % (a mean square of 0.91 over shifted seeds), well inside the
interval's tolerance. Their mean must be [`unbiased`](@ref), which detects a common bias too
weak for any single comparison. Two test sets with the same pull ran the same chain, against
the rule that one test set reads one chain.
"""
function test_recorded_pulls(dir)
    records = recorded_pulls(dir)
    chains = independent_pulls(records)
    z = [r.pull for r in chains]
    return Test.@testset "Pulls of the comparisons with exact values, all files together" begin
        @info "Combined pulls" comparisons = length(records) without_converged_error = count(r -> !r.converged, records) independent = length(z) mean = isempty(z) ? 0.0 : pull_mean(z) variance = isempty(z) ? 0.0 : pull_variance(z) interval = variance_interval(max(length(z), 1)) false_failure_bound = false_failure_bound(records)
        println("Independent pulls, largest first:")
        for r in sort(chains; by = r -> -abs(r.pull))
            println(rpad(round(r.pull; digits = 3), 8), r.file, ": ", r.description)
        end
        if !isempty(z)
            Test.@test calibrated(z)
            Test.@test unbiased(z)
            Test.@test allunique(z)
        end
    end
end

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

# Quantile of χ²_K/K with lower tail probability p.
chi2_per_dof(K, p) = 2 * gamma_inc_inv(K / 2, p, 1 - p) / K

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
function variance_interval(K; tolerance = 0.12, z = 3.72)
    p = erfc(z / √2) / 2
    return chi2_per_dof(K, p) / (1 + tolerance)^2, chi2_per_dof(K, 1 - p) / (1 - tolerance)^2
end

"""`true` when the mean squared pull lies in the [`variance_interval`](@ref) of its count."""
function calibrated(p; kwargs...)
    lo, hi = variance_interval(length(p); kwargs...)
    return lo < pull_variance(p) < hi
end

"""`true` when the mean pull is within `z` standard errors of zero, taking unit variance."""
unbiased(p; z = 3.72) = abs(pull_mean(p)) < z / sqrt(length(p))
