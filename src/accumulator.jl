const NLEVELS = 40

"""
    BinningAccumulator()

Online blocking analysis of a correlated time series in constant memory. Level `l` holds
the running sum and sum of squares of block means over blocks of `2^(l-1)` samples. The
error estimate is the largest standard error over levels that still hold at least 32
blocks, which is the plateau value once blocks are longer than the autocorrelation time.
"""
mutable struct BinningAccumulator
    const sums::Vector{Float64}
    const squares::Vector{Float64}
    const counts::Vector{Int}
    const pending::Vector{Float64}
    const haspending::Vector{Bool}
end

BinningAccumulator() = BinningAccumulator(
    zeros(NLEVELS), zeros(NLEVELS), zeros(Int, NLEVELS), zeros(NLEVELS), falses(NLEVELS) |> collect,
)

function Base.push!(acc::BinningAccumulator, x::Float64)
    level = 1
    @inbounds while level <= NLEVELS
        acc.sums[level] += x
        acc.squares[level] += x * x
        acc.counts[level] += 1
        if acc.haspending[level]
            x = (acc.pending[level] + x) / 2
            acc.haspending[level] = false
            level += 1
        else
            acc.pending[level] = x
            acc.haspending[level] = true
            break
        end
    end
    return acc
end

Base.length(acc::BinningAccumulator) = acc.counts[1]

"""
    estimate(acc::BinningAccumulator) -> (mean, error)

Mean of all samples and its standard error corrected for autocorrelation by blocking.
"""
function estimate(acc::BinningAccumulator)
    n = acc.counts[1]
    n > 1 || throw(ArgumentError("need at least two samples, have $n"))
    mean = acc.sums[1] / n
    err = 0.0
    for level in 1:NLEVELS
        k = acc.counts[level]
        k >= 32 || break
        μ = acc.sums[level] / k
        variance = max(acc.squares[level] / k - μ^2, 0.0) * k / (k - 1)
        err = max(err, sqrt(variance / k))
    end
    return (mean, err)
end
