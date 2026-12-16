# Independent replicas. The quantities compared in the invariant and distribution tests are
# strongly correlated within one chain (the slices of one worldline, the bins of one
# histogram, two particles of one configuration), so their errors come from the spread over
# independently seeded chains, which needs no model of those correlations.
using PathIntegralMonteCarlo
using SpecialFunctions: beta_inc

"""
    replicas(run, seeds) -> Matrix{Float64}

Row r holds the vector `run(seeds[r])`, the results of one independent chain.
"""
replicas(run, seeds) = reduce(vcat, (permutedims(collect(Float64, run(seed))) for seed in seeds))

"""Mean and standard error over the replicas (rows) of every column."""
function replica_estimates(x::AbstractMatrix)
    n = size(x, 1)
    μ = vec(sum(x; dims = 1)) ./ n
    σ = [sqrt(sum(abs2, view(x, :, k) .- μ[k]) / (n - 1) / n) for k in axes(x, 2)]
    return μ, σ
end

"""
    largest_deviation(x, expected = 0) -> Float64

The largest |mean - expected| over the columns of the replica matrix `x`, in units of the
standard error of that column. A column that is the same in every replica counts as zero
when it equals `expected` and as infinite otherwise.
"""
function largest_deviation(x::AbstractMatrix, expected = 0.0)
    μ, σ = replica_estimates(x)
    return maximum(eachindex(μ)) do k
        Δ = abs(μ[k] - (expected isa Number ? expected : expected[k]))
        σ[k] > 0 ? Δ / σ[k] : (Δ == 0 ? 0.0 : Inf)
    end
end

"""
Whether every column of `x` agrees with `expected` within `nσ` standard errors. The default
is five, not the four of a single comparison: one call holds tens of columns, and the mean
over a few dozen replicas in units of its estimated error has the tails of a Student
distribution, heavier than normal. At 48 replicas a column passes five by chance once in
10⁵ calls.
"""
vanishes(x::AbstractMatrix, expected = 0.0; nσ = 5) = largest_deviation(x, expected) < nσ

"""
    contrasts(a) -> Vector{Float64}

Deviations of the entries of `a` from their mean, followed by the cosine and sine of its
first two harmonics in the index, of those below n/2: harmonic n is the mean itself, and the
sine of harmonic n/2 vanishes up to rounding, whose error is no measure of it. All of them
have zero expectation when the entries of `a` have equal expectations; the deviations find one
entry that differs, the harmonics a slow trend along the index.
"""
function contrasts(a::AbstractVector)
    n, mean = length(a), sum(a) / length(a)
    return vcat(a .- mean, [sum(a[j] * f(2π * k * (j - 1) / n) for j in 1:n) / n for k in 1:min(2, (n - 1) ÷ 2) for f in (cos, sin)])
end

"""
Whether the columns of each replica row have equal expectations: every contrast of
[`contrasts`](@ref) vanishes within `nσ` standard errors over the replicas.
"""
uniform(x::AbstractMatrix; nσ = 5) = vanishes(reduce(vcat, (permutedims(contrasts(row)) for row in eachrow(x))); nσ)
largest_contrast(x::AbstractMatrix) = largest_deviation(reduce(vcat, (permutedims(contrasts(row)) for row in eachrow(x))))

"""
The relative difference between one column and the mean of all that [`uniform`](@ref) would
find: `nσ` times the largest standard error of a column's deviation, over the overall mean.
"""
function resolution(x::AbstractMatrix; nσ = 5)
    deviations = x .- sum(x; dims = 2) ./ size(x, 2)
    return nσ * maximum(last(replica_estimates(deviations))) / abs(sum(x) / length(x))
end

"""Two-sided tail probability P(|T| > t) of Student's t with `ν` degrees of freedom."""
student_tail(t, ν) = first(beta_inc(ν / 2, 1 / 2, ν / (ν + t^2)))

"""
    smallest_tail(samples) -> (p, count)

`samples` holds one array per independent chain, with entries of zero expectation under the
hypothesis tested. For every entry the mean over the R chains in units of its standard error
([`replica_estimates`](@ref)) follows Student's t with R - 1 degrees of freedom; returns the
smallest two-sided tail probability over the entries and the number of entries tested.
Entries that are the same in every chain carry no information and are left out.
"""
function smallest_tail(samples)
    R = length(samples)
    mean, error = replica_estimates(replicas(vec, samples))
    smallest, count = 1.0, 0
    for i in eachindex(mean, error)
        if error[i] > 0
            smallest = min(smallest, student_tail(mean[i] / error[i], R - 1))
            count += 1
        end
    end
    count > 0 || throw(ArgumentError("no non-constant entries in samples"))
    return smallest, count
end

"""
    consistent(samples; p = 6.3e-5) -> Bool

Whether every entry of `samples` (see [`smallest_tail`](@ref)) is compatible with zero. The
entries are correlated in an unknown way, so the bound is Bonferroni's: the test fails with
probability at most `p` when the hypothesis holds, whatever the correlation. The default is
the two-sided tail of four standard deviations, as in `agrees`.
"""
function consistent(samples; p = 6.3e-5)
    smallest, count = smallest_tail(samples)
    return smallest * count > p
end
