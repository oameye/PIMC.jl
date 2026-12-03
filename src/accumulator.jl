const NLEVELS = 40
# Fewest blocks a level needs for its standard error to count in the estimate.
const MIN_BLOCKS = 32

"""
    BinningAccumulator()

Online blocking analysis of a correlated time series in constant memory. Level `l` holds
the running sum and sum of squares of block means over blocks of `2^(l-1)` samples; while
its count is odd it also holds the last block mean, waiting for a partner. The
error estimate is the largest standard error over levels that still hold at least 32
blocks, which is the plateau value once blocks are longer than the autocorrelation time.
"""
struct BinningAccumulator
    sums::Vector{Float64}
    squares::Vector{Float64}
    counts::Vector{Int}
    pending::Vector{Float64}
    BinningAccumulator() = new(zeros(NLEVELS), zeros(NLEVELS), zeros(Int, NLEVELS), zeros(NLEVELS))
end

function Base.push!(acc::BinningAccumulator, x::Float64)
    level = 1
    # bounds: the only constructor gives every vector NLEVELS entries, and level <= NLEVELS
    @inbounds while level <= NLEVELS
        acc.sums[level] += x
        acc.squares[level] += x * x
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

"""
    estimate(acc::BinningAccumulator) -> (; mean, error)
    estimate(observable) -> (; mean, error)

Mean of all samples and its standard error corrected for autocorrelation by blocking: the
largest standard error over the levels that hold at least 32 blocks, and never less than the
naive error of the samples themselves. With few samples it is only that naive error, which
underestimates a correlated series. For an observable it is the estimate of its scalar: the
energy, the mean square pair distance, the exchange fraction.
"""
function estimate(acc::BinningAccumulator)
    n = acc.counts[1]
    n > 1 || throw(ArgumentError("need at least two samples, have $n"))
    err = 0.0
    for level in 1:NLEVELS
        k = acc.counts[level]
        level == 1 || k >= MIN_BLOCKS || break
        err = max(err, sqrt(block_variance(acc, level) / k))
    end
    return (; mean = acc.sums[1] / n, error = err)
end

"""Unbiased variance of the block means at `level` (at least two blocks)."""
function block_variance(acc::BinningAccumulator, level::Int)
    k = acc.counts[level]
    μ = acc.sums[level] / k
    return max(acc.squares[level] / k - μ^2, 0.0) * k / (k - 1)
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
    estimate(acc::RatioAccumulator) -> (; mean, error)

The ratio of the means and its standard error: the largest over the levels that hold at
least 32 blocks of the error of (a - R b)/⟨b⟩, and never less than its naive error.
"""
function estimate(acc::RatioAccumulator)
    n = length(acc)
    n > 1 || throw(ArgumentError("need at least two samples, have $n"))
    ā, b̄ = estimate(acc.numerator).mean, estimate(acc.denominator).mean
    b̄ != 0 || throw(ArgumentError("the mean of the denominator is zero"))
    R = ā / b̄
    err = 0.0
    for level in 1:NLEVELS
        k = acc.numerator.counts[level]
        level == 1 || k >= MIN_BLOCKS || break
        err = max(err, sqrt(linearised_variance(acc, level, R) / k) / abs(b̄))
    end
    return (; mean = R, error = err)
end

"""
Variance of the block means of a - R b at `level`, from the block variances of a, b and
a + b: Var(a) - 2R Cov(a, b) + R² Var(b), with Cov(a, b) = [Var(a + b) - Var(a) - Var(b)]/2.
Clamped at zero, which rounding can undershoot when a - R b barely fluctuates.
"""
function linearised_variance(acc::RatioAccumulator, level::Int, R::Float64)
    va, vb = block_variance(acc.numerator, level), block_variance(acc.denominator, level)
    covariance = (block_variance(acc.sum, level) - va - vb) / 2
    return max(va - 2R * covariance + R^2 * vb, 0.0)
end
