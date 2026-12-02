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
    mean = acc.sums[1] / n
    err = 0.0
    for level in 1:NLEVELS
        k = acc.counts[level]
        level == 1 || k >= MIN_BLOCKS || break
        μ = acc.sums[level] / k
        variance = max(acc.squares[level] / k - μ^2, 0.0) * k / (k - 1)
        err = max(err, sqrt(variance / k))
    end
    return (; mean, error = err)
end
