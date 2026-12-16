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
plateau value once blocks are longer than the autocorrelation time. The levels are held in
arrays: one accumulator of a [`Chains`](@ref) batch holds them for every chain, with a chain
index, and the accumulator of one chain is a view into them.

An accumulator that has pooled others ([`pool!`](@ref PathIntegralMonteCarlo.pool!)) is read, not pushed to.
"""
struct BinningAccumulator{V <: AbstractArray{Float64}, W <: AbstractArray{Int}}
    deviations::V
    squares::V
    counts::W
    pending::V
    # TOTAL: the sum of all samples; SHIFT: the first sample; PARTS, PART_DEVIATIONS and PART_SQUARES: the
    # pooled parts, how many (zero for an accumulator pushed to directly) and the sum and sum of squares of
    # their means from SHIFT (`part_moments`)
    sums::V
end

const TOTAL, SHIFT, PARTS, PART_DEVIATIONS, PART_SQUARES = 1, 2, 3, 4, 5

BinningAccumulator() = BinningAccumulator(zeros(NLEVELS), zeros(NLEVELS), zeros(Int, NLEVELS), zeros(NLEVELS), zeros(5))

"""The type of `BinningAccumulator()`, which holds its levels in arrays of its own."""
const OwnBinningAccumulator = BinningAccumulator{Vector{Float64}, Vector{Int}}

function Base.push!(acc::BinningAccumulator, x::Float64)
    acc.counts[1] == 0 && (acc.sums[SHIFT] = x)
    acc.sums[TOTAL] += x
    shift = acc.sums[SHIFT]
    level = 1
    # bounds: every vector holds the levels of `counts`: the constructor gives the four of
    # them NLEVELS entries, a batch of chains its own equal number, and level <= that number
    @inbounds while level <= length(acc.counts)
        y = x - shift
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

function Base.empty!(acc::BinningAccumulator)
    fill!(acc.deviations, 0.0)
    fill!(acc.squares, 0.0)
    fill!(acc.counts, 0)
    fill!(acc.pending, 0.0)
    fill!(acc.sums, 0.0)
    return acc
end

# Unbiased variance of the block means of `level`, from the deviations from the first sample.
function block_variance(acc::BinningAccumulator, level::Int)
    k = acc.counts[level]
    μ = acc.deviations[level] / k
    return max(acc.squares[level] / k - μ^2, 0.0) * k / (k - 1)
end

# The sums Σ(x - a) and Σ(x - a)² of `k` values about the point `a`, taken about `c`.
function reshift(k::Int, deviations::Float64, squares::Float64, a::Float64, c::Float64)
    δ = a - c
    return deviations + k * δ, squares + 2δ * deviations + k * δ^2
end

# Number of parts, and the sum and sum of squares of their means from `acc.shift`.
function part_moments(acc::BinningAccumulator)
    acc.sums[PARTS] > 0 && return Int(acc.sums[PARTS]), acc.sums[PART_DEVIATIONS], acc.sums[PART_SQUARES]
    acc.counts[1] == 0 && return 0, 0.0, 0.0
    m = acc.sums[TOTAL] / acc.counts[1] - acc.sums[SHIFT]
    return 1, m, m^2
end

"""
    pool!(dest, src)

Add the samples of `src` to `dest`, an accumulator of the same type or an observable, or a
tuple or named tuple of observables, built for systems of the same shape. The blocks of every
level are pooled: the counts, the sums and the sums of squares add, after the deviations
are moved to the first sample of `dest`, so that the blocked error of `dest` is that of
all the blocks of both. A [`HistogramAccumulator`](@ref) adds its blocks index by index, after
bringing both to the longer block length, so that each pooled block is a cluster of samples of
independent runs, and the error of its points is that of the spread of those clusters
(delta method, see `estimate`). Pooling into an empty accumulator copies `src`, so a pool of
one part is that part. A pool of pools is the pool of all the parts up to rounding for
a [`BinningAccumulator`](@ref) and for histograms of runs of one length; histograms of runs of
different lengths pool to clusters that depend on the order, equal in their sums and in the
statistics of their errors. The means of the parts are kept for [`replica_error`](@ref). Pooled
samples are of independent runs: the means of the parts estimate the same quantity, and
their number of samples is the same. An observable is pooled field by field; its buffers and the moves it refers to are not
touched. Returns `dest`.
"""
function pool!(dest::BinningAccumulator, src::BinningAccumulator)
    n = src.counts[1]
    n == 0 && return dest
    if dest.counts[1] == 0
        copyto!(dest.deviations, src.deviations)
        copyto!(dest.squares, src.squares)
        copyto!(dest.counts, src.counts)
        copyto!(dest.pending, src.pending)
        copyto!(dest.sums, src.sums)
        return dest
    end
    parts_d, deviations_d, squares_d = part_moments(dest)
    parts_s, deviations_s, squares_s = part_moments(src)
    deviations_s, squares_s = reshift(parts_s, deviations_s, squares_s, src.sums[SHIFT], dest.sums[SHIFT])
    # bounds: the only constructor gives every vector NLEVELS entries
    @inbounds for level in 1:NLEVELS
        k = src.counts[level]
        d, q = reshift(k, src.deviations[level], src.squares[level], src.sums[SHIFT], dest.sums[SHIFT])
        dest.deviations[level] += d
        dest.squares[level] += q
        dest.counts[level] += k
    end
    dest.sums[TOTAL] += src.sums[TOTAL]
    dest.sums[PARTS] = parts_d + parts_s
    dest.sums[PART_DEVIATIONS] = deviations_d + deviations_s
    dest.sums[PART_SQUARES] = squares_d + squares_s
    return dest
end

# Unbiased variance of the means of the parts of `acc`, and their number; at least two parts.
function replica_variance(acc::BinningAccumulator)
    parts, deviations, squares = part_moments(acc)
    parts >= 2 || throw(ArgumentError("need at least two pooled replicas, have $parts"))
    μ = deviations / parts
    return max(squares / parts - μ^2, 0.0) * parts / (parts - 1), parts
end

"""
    replica_error(acc::BinningAccumulator) -> Float64
    replica_error(observable) -> Float64

Standard error of the mean from the spread of the means of the pooled replicas
([`pool!`](@ref PathIntegralMonteCarlo.pool!)): √(s²/R) with s² the unbiased variance of the R means. It rests
on nothing but the independence of the replicas, whose samples are equally many, not on a
model of the autocorrelation within one. For an observable it is the error of the scalar
that [`estimate`](@ref) returns. It agrees with the blocked error of the pool when the
blocks are longer than the autocorrelation time, to a relative 1/√(2(R - 1)). Throws an
`ArgumentError` unless at least two replicas were pooled.
"""
function replica_error(acc::BinningAccumulator)
    variance, parts = replica_variance(acc)
    return sqrt(variance / parts)
end

"""
    estimate(acc::BinningAccumulator) -> (; mean, error, effective_samples)
    estimate(observable) -> (; mean, error, effective_samples)

Mean of all samples, its standard error corrected for autocorrelation by blocking, and the
effective sample size, the number of independent samples that error stands for. For an
observable it is the estimate of its scalar: the energy, the mean square pair distance, the
exchange fraction. [`HistogramAccumulator`](@ref) and [`ParameterDerivative`](@ref) are the
exceptions: they return `(; mean, error)` without an effective sample size (as vectors over
the points for a histogram, and as jackknife scalars for a parameter derivative).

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
    return (; mean = acc.sums[TOTAL] / n, error = err, effective_samples)
end

"""
Standard error of the mean and effective sample size of a series of `n = counts[1]`
samples, from the unbiased variance `variance(level)` of its block means at each level: the
largest standard error over level 1 and the levels that hold at least 32 blocks, and
n_eff = variance(1)/error², or 0 when the error is 0.
"""
function blocked_error(variance::F, counts::AbstractVector{Int}) where {F}
    v₁ = variance(1)
    err = sqrt(v₁ / counts[1])
    for level in 2:length(counts)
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
struct RatioAccumulator{B <: BinningAccumulator}
    numerator::B
    denominator::B
    sum::B
end

RatioAccumulator() = RatioAccumulator(BinningAccumulator(), BinningAccumulator(), BinningAccumulator())

const OwnRatioAccumulator = RatioAccumulator{OwnBinningAccumulator}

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
estimate(acc::RatioAccumulator) = delta_method((ā, b̄) -> (ā / b̄, 1.0, -ā / b̄, b̄), acc)

"""
    delta_method(g, acc::RatioAccumulator) -> (; mean, error, effective_samples)

Estimate of a function of the means ⟨a⟩ and ⟨b⟩ of the two series, to first order in their
errors. `g(ā, b̄)` returns `(value, ca, cb, d)`: the value of the function at the means and
the linearised series (ca·a + cb·b)/d, whose blocked error ([`BinningAccumulator`](@ref)) is
the error of the value. Throws an `ArgumentError` with fewer than two samples or when ⟨b⟩ is
zero.
"""
function delta_method(g::G, acc::RatioAccumulator) where {G}
    n = length(acc)
    n > 1 || throw(ArgumentError("need at least two samples, have $n"))
    ā, b̄ = acc.numerator.sums[TOTAL] / n, acc.denominator.sums[TOTAL] / n
    b̄ != 0 || throw(ArgumentError("the mean of the denominator is zero"))
    value, ca, cb, d = g(ā, b̄)
    variance = level -> combined_variance(acc, level, ca, cb) / d^2
    err, effective_samples = blocked_error(variance, acc.numerator.counts)
    return (; mean = value, error = err, effective_samples)
end

"""
Variance of the block means of ca·a + cb·b at `level`, from the block variances of a, b and
a + b: ca² Var(a) + 2 ca cb Cov(a, b) + cb² Var(b), with
Cov(a, b) = [Var(a + b) - Var(a) - Var(b)]/2. Clamped at zero, which rounding can undershoot
when ca·a + cb·b barely fluctuates.
"""
function combined_variance(acc::RatioAccumulator, level::Int, ca::Float64, cb::Float64)
    return combine_variances(block_variance(acc.numerator, level), block_variance(acc.denominator, level), block_variance(acc.sum, level), ca, cb)
end

combine_variances(va::Float64, vb::Float64, vsum::Float64, ca::Float64, cb::Float64) =
    max(ca^2 * va + 2 * ca * cb * (vsum - va - vb) / 2 + cb^2 * vb, 0.0)

function pool!(dest::RatioAccumulator, src::RatioAccumulator)
    pool!(dest.numerator, src.numerator)
    pool!(dest.denominator, src.denominator)
    pool!(dest.sum, src.sum)
    return dest
end

"""
    replica_error(acc::RatioAccumulator) -> Float64

Standard error of the ratio ⟨a⟩/⟨b⟩ from the spread of the pooled replicas, to first order:
√(s²/R) with s² the variance over replicas of the linearised series (a - R b)/⟨b⟩, from
those of a, b and a + b as in `estimate`. Throws an `ArgumentError` unless at least two
replicas were pooled.
"""
replica_error(acc::RatioAccumulator) = delta_replica_error((ā, b̄) -> (ā / b̄, 1.0, -ā / b̄, b̄), acc)

# As `delta_method`, with the variance over replicas of the series (ca·a + cb·b)/d.
function delta_replica_error(g::G, acc::RatioAccumulator) where {G}
    va, parts = replica_variance(acc.numerator)
    vb, _ = replica_variance(acc.denominator)
    vsum, _ = replica_variance(acc.sum)
    n = length(acc)
    ā, b̄ = acc.numerator.sums[TOTAL] / n, acc.denominator.sums[TOTAL] / n
    b̄ != 0 || throw(ArgumentError("the mean of the denominator is zero"))
    _, ca, cb, d = g(ā, b̄)
    return sqrt(combine_variances(va, vb, vsum, ca, cb) / d^2 / parts)
end

# Block histograms a `HistogramAccumulator` holds: twice the fewest blocks an error rests on,
# so that merging pairs of a full set leaves `MIN_BLOCKS`.
const NBLOCKS = 2 * MIN_BLOCKS

# Most points a `HistogramAccumulator` holds: its blocks then take 512 MB, or 1 GB with a
# denominator per point.
const MAX_POINTS = 10^6

"""
    HistogramAccumulator(npoints; denominators = 1)

Batch-means analysis of a histogram or profile whose `npoints` points are ratios of two
averages, ⟨aᵢ⟩/⟨bᵢ⟩, sampled together. Each sample adds to the numerators aᵢ of its points
([`add_numerator!`](@ref PathIntegralMonteCarlo.add_numerator!)) and to the denominators
([`add_denominator!`](@ref PathIntegralMonteCarlo.add_denominator!)), and ends with
[`end_sample!`](@ref PathIntegralMonteCarlo.end_sample!). With `denominators = 1` every point shares one
denominator, such as the number of samples or of closed configurations; with
`denominators = npoints` point i has its own, such as the density of the bin of a local
fraction. Throws an `ArgumentError` for any other count, and for more than 10⁶ points.

The samples are summed into consecutive blocks of equal length, 64 of them: when every block
is complete, neighbours are merged in pairs and the block length doubles, so a run of any
length ends with 32 to 63 complete blocks, each as long as the run divided by that number.
The memory is 64 histograms of numerators and 64 of denominators, whatever the run length:
512 bytes per point with a shared denominator, 1024 with one per point, at most 1 GB. A
sample costs only its additions, as for a histogram of means; the error of each point
follows from the spread of its block means ([`estimate`](@ref)).
"""
struct HistogramAccumulator{M <: AbstractArray{Float64}, Z <: AbstractArray{Int}}
    numerators::M    # npoints × NBLOCKS: numerator sums of each block
    denominators::M  # 1 or npoints × NBLOCKS: denominator sums of each block
    state::Z         # HIST_STATE_ENTRIES: block_length, complete, filling, samples
end

const HIST_BLOCK_LENGTH, HIST_COMPLETE, HIST_FILLING, HIST_SAMPLES = 1, 2, 3, 4
const HIST_STATE_ENTRIES = 4

const OwnHistogramAccumulator = HistogramAccumulator{Matrix{Float64}, Vector{Int}}

function HistogramAccumulator(npoints::Integer; denominators::Integer = 1)
    npoints >= 1 || throw(ArgumentError("a histogram needs at least one point, got $npoints"))
    npoints <= MAX_POINTS || throw(ArgumentError("a histogram holds at most $MAX_POINTS points, got $npoints"))
    denominators in (1, npoints) ||
        throw(ArgumentError("a histogram of $npoints points has 1 or $npoints denominators, got $denominators"))
    return HistogramAccumulator(zeros(npoints, NBLOCKS), zeros(denominators, NBLOCKS), [1, 0, 0, 0])
end

"""
    add_numerator!(acc::HistogramAccumulator, i, a)

Add `a` to the numerator of point `i` in the current sample. Throws a `BoundsError` for a
point outside the histogram.
"""
function add_numerator!(acc::HistogramAccumulator, i::Int, a::Float64)
    acc.numerators[i, acc.state[HIST_COMPLETE] + 1] += a
    return acc
end

"""
    add_denominator!(acc::HistogramAccumulator, j, b)

Add `b` to denominator `j` in the current sample: `j = 1` when the points share one
denominator, the point otherwise. Throws a `BoundsError` for a denominator the histogram
does not have.
"""
function add_denominator!(acc::HistogramAccumulator, j::Int, b::Float64)
    acc.denominators[j, acc.state[HIST_COMPLETE] + 1] += b
    return acc
end

"""
    end_sample!(acc::HistogramAccumulator)

Close the current sample: what [`add_numerator!`](@ref PathIntegralMonteCarlo.add_numerator!) and
[`add_denominator!`](@ref PathIntegralMonteCarlo.add_denominator!) added since the last call is one sample. A
sample may add nothing, and then counts with zero numerators and denominators.
"""
function end_sample!(acc::HistogramAccumulator)
    st = acc.state
    st[HIST_SAMPLES] += 1
    st[HIST_FILLING] += 1
    st[HIST_FILLING] == st[HIST_BLOCK_LENGTH] || return acc
    st[HIST_FILLING] = 0
    st[HIST_COMPLETE] += 1
    st[HIST_COMPLETE] == NBLOCKS && merge_blocks!(acc)
    return acc
end

function merge_histogram_array!(sums::AbstractMatrix{Float64})
    for k in 1:(NBLOCKS ÷ 2), i in axes(sums, 1)
        sums[i, k] = sums[i, 2k - 1] + sums[i, 2k]
    end
    for k in (NBLOCKS ÷ 2 + 1):NBLOCKS, i in axes(sums, 1)
        sums[i, k] = 0.0
    end
    return sums
end

"""
Merge the complete blocks in neighbouring pairs into `NBLOCKS ÷ 2` blocks of twice the
length, and clear the others.
"""
function merge_blocks!(acc::HistogramAccumulator)
    merge_histogram_array!(acc.numerators)
    merge_histogram_array!(acc.denominators)
    acc.state[HIST_COMPLETE] = NBLOCKS ÷ 2
    acc.state[HIST_BLOCK_LENGTH] *= 2
    return acc
end

Base.length(acc::HistogramAccumulator) = acc.state[HIST_SAMPLES]

# The first `ncols` columns of `sums`, added in groups of `g`: the blocks of a run seen
# through blocks `g` times as long. The last group may be short.
function coarsen(sums::AbstractMatrix{Float64}, ncols::Int, g::Int)
    out = zeros(size(sums, 1), cld(ncols, g))
    for l in 1:ncols, i in axes(sums, 1)
        out[i, cld(l, g)] += sums[i, l]
    end
    return out
end

# The blocks of `acc` at the block length `length`, the block being filled included as a
# block of its own, which is a shorter cluster of samples.
function blocks_at(acc::HistogramAccumulator, length::Int)
    st = acc.state
    ncols = st[HIST_COMPLETE] + (st[HIST_FILLING] > 0)
    g = length ÷ st[HIST_BLOCK_LENGTH]
    return coarsen(acc.numerators, ncols, g), coarsen(acc.denominators, ncols, g)
end

function pool!(dest::HistogramAccumulator, src::HistogramAccumulator)
    size(dest.numerators) == size(src.numerators) && size(dest.denominators) == size(src.denominators) ||
        throw(ArgumentError("cannot pool histograms of different shapes"))
    src.state[HIST_SAMPLES] == 0 && return dest
    if dest.state[HIST_SAMPLES] == 0
        copyto!(dest.numerators, src.numerators)
        copyto!(dest.denominators, src.denominators)
        copyto!(dest.state, src.state)
        return dest
    end
    # Both at the longer block length, and then block by block: the pooled block l is the sum
    # of the blocks l of the runs, a cluster of independent samples, whatever their number.
    # Neighbouring blocks of the run with the shorter blocks add up in groups, and the unmatched
    # blocks of the longer run stay as they are.
    len = max(dest.state[HIST_BLOCK_LENGTH], src.state[HIST_BLOCK_LENGTH])
    A, B = blocks_at(dest, len)
    A′, B′ = blocks_at(src, len)
    K = max(size(A, 2), size(A′, 2))
    fill!(dest.numerators, 0.0)
    fill!(dest.denominators, 0.0)
    dest.numerators[:, axes(A, 2)] .= A
    dest.denominators[:, axes(B, 2)] .= B
    dest.numerators[:, axes(A′, 2)] .+= A′
    dest.denominators[:, axes(B′, 2)] .+= B′
    dest.state[HIST_BLOCK_LENGTH] = len
    dest.state[HIST_COMPLETE] = K
    dest.state[HIST_FILLING] = 0
    dest.state[HIST_SAMPLES] += src.state[HIST_SAMPLES]
    return dest
end

"""
    estimate(acc::HistogramAccumulator) -> (; mean, error)

For every point i, the ratio Rᵢ = ⟨aᵢ⟩/⟨bᵢ⟩ of the means over all samples and its standard
error, as vectors. The error is that of the linearised series (aᵢ - Rᵢ bᵢ)/⟨bᵢ⟩ (delta method,
as for [`RatioAccumulator`](@ref)), from the spread of its block sums: the k complete blocks
and the block being filled, a fraction f of a block, which enters with weight 1/f. The
error and the mean rest on the same samples, so a point reached only in the block being
filled reports an error as large as that stretch warrants, not zero. Once a block is much
longer than the autocorrelation time the block sums are independent; k lies between 32 and
63 once the run has 32 samples, and the pulls (mean - exact)/error of a run long against its
autocorrelation time follow Student's t with about k - 1 degrees of freedom, of variance
1.03 to 1.07. A run not much longer than its autocorrelation time reports too small an
error, as for [`BinningAccumulator`](@ref); the block sums cannot tell. There is no
effective sample size per point, unlike the `estimate` of a scalar. A point whose
denominator sums to zero, such as a bin no sample reached, has mean and error zero. Throws
an `ArgumentError` with fewer than two samples, and when a shared denominator sums to zero,
so that no point is defined.
"""
function estimate(acc::HistogramAccumulator)
    n = length(acc)
    n > 1 || throw(ArgumentError("need at least two samples, have $n"))
    A, B, k = acc.numerators, acc.denominators, acc.state[HIST_COMPLETE]
    npoints, shared = size(A, 1), size(B, 1) == 1
    shared && sum(view(B, 1, :)) == 0 && throw(ArgumentError("the shared denominator of the histogram sums to zero"))
    # the block being filled is column k + 1 (zero when it holds no sample, as k < NBLOCKS
    # between samples) and is a fraction f of a block; with it the run has k + 1 block sums
    f = acc.state[HIST_FILLING] / acc.state[HIST_BLOCK_LENGTH]
    observations = f > 0 ? k + 1 : k
    mean, error = zeros(npoints), zeros(npoints)
    for i in 1:npoints
        j = shared ? 1 : i
        b = sum(view(B, j, :))
        b == 0 && continue
        R = sum(view(A, i, :)) / b
        mean[i] = R
        v = block_products(A, B, k, f, (i, j, R), (i, j, R))
        error[i] = sqrt((k + f) * v / (observations - 1)) / abs(b)
    end
    return (; mean, error)
end

# Σₗ zₗ z′ₗ over the blocks, with zₗ = Aᵢₗ - R Bⱼₗ the residual of point i, its denominator
# row j and ratio R, and z′ that of the second point. The zₗ sum to zero over all blocks by the
# definition of R; the block being filled, a fraction f of a block, has f times the variance.
function block_products(A::AbstractMatrix{Float64}, B::AbstractMatrix{Float64}, k::Int, f::Float64, (i, j, R), (i′, j′, R′))
    v = 0.0
    for l in 1:k
        v += (A[i, l] - R * B[j, l]) * (A[i′, l] - R′ * B[j′, l])
    end
    f > 0 && (v += (A[i, k + 1] - R * B[j, k + 1]) * (A[i′, k + 1] - R′ * B[j′, k + 1]) / f)
    return v
end

"""
    covariance(acc::HistogramAccumulator; points)

Batch-means covariance matrix of the selected histogram points, in the order of `points`.
Each entry is the covariance of the corresponding ratio estimates, including shared or
pointwise denominator fluctuations. Select only the points needed: the result is a dense
matrix and its storage grows quadratically with their number. Point indices are checked by
the accumulator's arrays.
"""
function covariance(acc::HistogramAccumulator; points)
    n = length(acc)
    n > 1 || throw(ArgumentError("need at least two samples, have $n"))
    A, B, k = acc.numerators, acc.denominators, acc.state[HIST_COMPLETE]
    shared = size(B, 1) == 1
    shared && sum(view(B, 1, :)) == 0 && throw(ArgumentError("the shared denominator of the histogram sums to zero"))
    f = acc.state[HIST_FILLING] / acc.state[HIST_BLOCK_LENGTH]
    observations = f > 0 ? k + 1 : k
    # (point, denominator row, ratio) and the denominator sum of each selected point
    terms = map(points) do i
        checkbounds(A, i, 1)
        j = shared ? 1 : i
        b = sum(view(B, j, :))
        (i, j, b == 0 ? 0.0 : sum(view(A, i, :)) / b), b
    end
    C = zeros(length(terms), length(terms))
    for q in eachindex(terms), p in 1:q
        (x, b), (x′, b′) = terms[p], terms[q]
        (b == 0 || b′ == 0) && continue
        C[p, q] = C[q, p] = (k + f) * block_products(A, B, k, f, x, x′) / (observations - 1) / (b * b′)
    end
    return C
end

"""
Number of points `nbins^dim` of a regular grid of `nbins` per axis in `dim` dimensions.
Throws an `ArgumentError` when it exceeds the 10⁶ points a `HistogramAccumulator` holds,
before the power can overflow.
"""
function grid_points(nbins::Integer, dim::Int)
    nbins >= 1 || throw(ArgumentError("nbins must be positive"))
    points = 1
    for _ in 1:dim
        points *= Int(nbins)
        points <= MAX_POINTS ||
            throw(ArgumentError("a grid of $nbins bins per axis in $dim dimensions exceeds the $MAX_POINTS points a histogram holds"))
    end
    return points
end

"""Number of points of the histogram."""
npoints(acc::HistogramAccumulator) = size(acc.numerators, 1)

"""
Delete-one-block jackknife of a function `f(R)`, a number or a vector of numbers taken
element by element, of the vector R of point ratios
⟨aᵢ⟩/⟨bᵢ⟩ of `acc`, over its k complete blocks (samples of the block being filled are left
out). With θ = f(R) of all k blocks and θ₍ₗ₎ = f(R₍ₗ₎) of the k - 1 others, returns
`(; mean, error)` with the bias-corrected mean k θ - (k - 1) θ̄ and the error
√((k - 1)/k Σₗ (θ₍ₗ₎ - θ̄)²), θ̄ the mean of the θ₍ₗ₎. For a ratio f = Rᵢ it is the error of
`estimate` to first order; for a nonlinear f, such as the largest eigenvalue of a matrix of
points, it also removes the bias of order 1/n of f(R). A point whose denominator is zero
enters R as zero. Throws an `ArgumentError` before two complete blocks, when a shared
denominator sums to zero, and when it sums to zero once one block is left out.

With several histograms, `f(R₁, R₂, …)` takes the ratios of each, and block l of all of them
is deleted together, so that the correlation of the histograms enters the error. They must
have the same block length and number of complete blocks, which histograms filled by the same
number of samples have; otherwise an `ArgumentError` is thrown.
"""
function jackknife(f::F, accs::Vararg{HistogramAccumulator, N}) where {F, N}
    k = first(accs).state[HIST_COMPLETE]
    bl = first(accs).state[HIST_BLOCK_LENGTH]
    all(acc -> acc.state[HIST_COMPLETE] == k && acc.state[HIST_BLOCK_LENGTH] == bl, accs) ||
        throw(ArgumentError("the histograms differ in block length or number of complete blocks: they were not filled by the same samples"))
    k >= 2 || throw(ArgumentError("the jackknife needs two complete blocks, have $k"))
    As = map(acc -> view(acc.numerators, :, 1:k), accs)
    Bs = map(acc -> view(acc.denominators, :, 1:k), accs)
    a, b = map(A -> vec(sum(A; dims = 2)), As), map(B -> vec(sum(B; dims = 2)), Bs)
    for B in b
        length(B) == 1 && B[1] == 0 && throw(ArgumentError("the shared denominator of the histogram sums to zero"))
    end
    R = map(similar, a)
    θ = f(map(block_ratios!, R, a, b)...)
    leftout = map(1:k) do l
        rest = map((B, bl) -> bl .- view(B, :, l), Bs, b)
        for r in rest
            length(r) == 1 && r[1] == 0 &&
                throw(ArgumentError("the shared denominator of the histogram lies in block $l alone, so leaving it out leaves no point defined"))
        end
        f(map(block_ratios!, R, map((al, A) -> al .- view(A, :, l), a, As), rest)...)
    end
    # `init` gives the sums of vectors a zero without asking for one of the element type
    θ̄ = sum(leftout; init = zero(θ)) / k
    return (; mean = k .* θ .- (k - 1) .* θ̄, error = sqrt.((k - 1) / k .* sum(x -> abs2.(x .- θ̄), leftout; init = zero(θ))))
end

"""Fill `R` with the ratios aᵢ/b_j, j = 1 for a shared denominator and i otherwise, and 0 where b_j = 0."""
function block_ratios!(R::Vector{Float64}, a::Vector{Float64}, b::Vector{Float64})
    shared = length(b) == 1
    for i in eachindex(R, a)
        d = b[shared ? 1 : i]
        R[i] = d == 0 ? 0.0 : a[i] / d
    end
    return R
end
