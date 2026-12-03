const NLEVELS = 40
# Fewest blocks a level needs for its standard error to count in the estimate.
const MIN_BLOCKS = 32

"""
    BinningAccumulator()

Online blocking analysis of a correlated time series in constant memory. Level `l` holds
the sum and the sum of squares of the deviations from the first sample of the block means
over blocks of `2^(l-1)` samples; while its count is odd it also holds the last block mean,
waiting for a partner. Deviations from the first sample keep the variances free of
cancellation, and make them exactly zero for a constant series. The error estimate is
the largest standard error over levels that still hold at least 32 blocks, which is the
plateau value once blocks are longer than the autocorrelation time.
"""
mutable struct BinningAccumulator
    const deviations::Vector{Float64}
    const squares::Vector{Float64}
    const counts::Vector{Int}
    const pending::Vector{Float64}
    total::Float64
    shift::Float64
    BinningAccumulator() = new(zeros(NLEVELS), zeros(NLEVELS), zeros(Int, NLEVELS), zeros(NLEVELS), 0.0, 0.0)
end

function Base.push!(acc::BinningAccumulator, x::Float64)
    acc.counts[1] == 0 && (acc.shift = x)
    acc.total += x
    level = 1
    # bounds: the only constructor gives every vector NLEVELS entries, and level <= NLEVELS
    @inbounds while level <= NLEVELS
        y = x - acc.shift
        acc.deviations[level] += y
        acc.squares[level] += y * y
        acc.counts[level] += 1
        if iseven(acc.counts[level])
            x = (acc.pending[level] + x) / 2   # completes a block of the next level
            level += 1
        else
            acc.pending[level] = x
            break
        end
    end
    return acc
end

Base.length(acc::BinningAccumulator) = acc.counts[1]

# Unbiased variance of the block means of `level`, from the deviations from the first sample.
function block_variance(acc::BinningAccumulator, level::Int)
    k = acc.counts[level]
    μ = acc.deviations[level] / k
    return max(acc.squares[level] / k - μ^2, 0.0) * k / (k - 1)
end

"""
    estimate(acc::BinningAccumulator) -> (; mean, error, effective_samples)
    estimate(observable) -> (; mean, error, effective_samples)

Mean of all samples, its standard error corrected for autocorrelation by blocking, and the
effective sample size, the number of independent samples that error stands for. For an
observable it is the estimate of its scalar: the energy, the mean square pair distance, the
exchange fraction.

The error is the largest standard error over the levels that hold at least 32 blocks, and
never less than the naive error σ/√n of the n samples, σ² their sample variance. The
effective sample size is n_eff = σ²/error², between 0 and n; n/n_eff is the statistical
inefficiency, 2τ_int for an integrated autocorrelation time τ_int in samples.

The error is reliable only when n_eff is large. A run not much longer than its
autocorrelation time reports too small an error, and since a level counts only with 32
blocks, its n_eff then stays near 32 to 64. On series with a known variance of the mean, the
pulls (mean - exact)/error have a variance above 100 for n_eff below 40, 2 to 15 for n_eff
from 40 to 64, 1.2 to 1.4 from 64 to 200, and 0.9 to 1.05 above 200: the error is unreliable
below n_eff ≈ 40 and calibrated above n_eff ≈ 200. A series without fluctuations, such as an
exchange fraction that never changed, reports error 0 and n_eff = 0, never a perfect
measurement.
"""
function estimate(acc::BinningAccumulator)
    n = acc.counts[1]
    n > 1 || throw(ArgumentError("need at least two samples, have $n"))
    variance = level -> block_variance(acc, level)
    err, effective_samples = blocked_error(variance, acc.counts)
    return (; mean = acc.total / n, error = err, effective_samples)
end

"""
Standard error of the mean and effective sample size of a series of `n = counts[1]`
samples, from the unbiased variance `variance(level)` of its block means at each level: the
largest standard error over level 1 and the levels that hold at least 32 blocks, and
n_eff = variance(1)/error², or 0 when the error is 0.
"""
function blocked_error(variance::F, counts::Vector{Int}) where {F}
    v₁ = variance(1)
    err = sqrt(v₁ / counts[1])
    for level in 2:NLEVELS
        k = counts[level]
        k >= MIN_BLOCKS || break
        err = max(err, sqrt(variance(level) / k))
    end
    effective_samples = err > 0 ? v₁ / err^2 : 0.0
    return err, effective_samples
end

"""
    RatioAccumulator()

Blocking analysis of the ratio ⟨a⟩/⟨b⟩ of the means of two series sampled together, for an
estimator that is a quotient of two averages. Its error is that of the linearised series
(a - R b)/⟨b⟩ with R the ratio (delta method), taken by the same blocking as
[`BinningAccumulator`](@ref): at each level the variance of a - R b follows from the block
variances of a, b and a + b.
"""
struct RatioAccumulator
    numerator::BinningAccumulator
    denominator::BinningAccumulator
    sum::BinningAccumulator
    RatioAccumulator() = new(BinningAccumulator(), BinningAccumulator(), BinningAccumulator())
end

function Base.push!(acc::RatioAccumulator, a::Float64, b::Float64)
    push!(acc.numerator, a)
    push!(acc.denominator, b)
    push!(acc.sum, a + b)
    return acc
end

Base.length(acc::RatioAccumulator) = length(acc.numerator)

"""
    estimate(acc::RatioAccumulator) -> (; mean, error, effective_samples)

The ratio R = ⟨a⟩/⟨b⟩ of the means, its standard error and its effective sample size, all
three those of the linearised series (a - R b)/⟨b⟩ under the blocking of
[`BinningAccumulator`](@ref). The error is the largest over the levels that hold at least
32 blocks, and never less than the naive error σ/√n of that series; the effective sample
size is σ²/error², with σ² the sample variance of the linearised series, so it means what
it means for a single series: n_eff well above 200 for a calibrated error, and 0 when the
error is 0.
"""
function estimate(acc::RatioAccumulator)
    n = length(acc)
    n > 1 || throw(ArgumentError("need at least two samples, have $n"))
    ā, b̄ = acc.numerator.total / n, acc.denominator.total / n
    b̄ != 0 || throw(ArgumentError("the mean of the denominator is zero"))
    R = ā / b̄
    variance = level -> linearised_variance(acc, level, R) / b̄^2
    err, effective_samples = blocked_error(variance, acc.numerator.counts)
    return (; mean = R, error = err, effective_samples)
end

"""
Variance of the block means of a - R b at `level`, from the block variances of a, b and
a + b: Var(a) - 2R Cov(a, b) + R² Var(b), with Cov(a, b) = [Var(a + b) - Var(a) - Var(b)]/2.
Clamped at zero, which rounding can undershoot when a - R b barely fluctuates.
"""
linearised_variance(acc::RatioAccumulator, level::Int, R::Float64) = combined_variance(acc, level, 1.0, -R)

"""
Variance of the block means of ca·a + cb·b at `level`, from the block variances of a, b and
a + b: ca² Var(a) + 2 ca cb Cov(a, b) + cb² Var(b), with Cov(a, b) as in
`linearised_variance`, clamped at zero.
"""
function combined_variance(acc::RatioAccumulator, level::Int, ca::Float64, cb::Float64)
    va, vb = block_variance(acc.numerator, level), block_variance(acc.denominator, level)
    covariance = (block_variance(acc.sum, level) - va - vb) / 2
    return max(ca^2 * va + 2 * ca * cb * covariance + cb^2 * vb, 0.0)
end
