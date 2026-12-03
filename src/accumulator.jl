# Error analysis of correlated series by batch means with a doubling block length
# (docs/derivations.md §16). One store of block sums, `HistogramAccumulator`, serves the
# histograms and profiles read by `distribution` and the scalar accumulators read by
# `estimate`.

# Blocks a `HistogramAccumulator` holds. Merging pairs of a full set leaves half of them, so
# an error rests on NBLOCKS ÷ 2 to NBLOCKS - 1 complete blocks.
const NBLOCKS = 64

"""
    HistogramAccumulator(npoints; denominators = 1)

Batch-means analysis of a histogram or profile whose `npoints` points are ratios of two
averages, ⟨aᵢ⟩/⟨bᵢ⟩, sampled together. Each sample adds to the numerators aᵢ of its points
([`add_numerator!`](@ref PIMC.add_numerator!)) and to the denominators
([`add_denominator!`](@ref PIMC.add_denominator!)), and ends with
[`end_sample!`](@ref PIMC.end_sample!). With `denominators = 1` every point shares one
denominator, such as the number of samples or of closed configurations; with
`denominators = npoints` point i has its own, such as the density of the bin of a local
fraction. Throws an `ArgumentError` for any other count, or for fewer than one point.

The samples are summed into consecutive blocks of equal length, 64 of them: when every block
is complete, neighbours are merged in pairs and the block length doubles, so a run of any
length from 32 samples on ends with 32 to 63 complete blocks, each as long as the run divided
by that number. The memory is 64 histograms of numerators and 64 of denominators, 512 bytes
per point and per denominator, whatever the run length, and a sample costs only its
additions; the error of each point follows from the spread of its block means
([`estimate`](@ref)). Read with `estimate(acc) -> (; mean, error)` and `length(acc)`, the
number of samples.
"""
mutable struct HistogramAccumulator
    const numerators::Matrix{Float64}    # npoints × NBLOCKS: numerator sums of each block
    const denominators::Matrix{Float64}  # 1 or npoints × NBLOCKS: denominator sums of each block
    block_length::Int                    # samples per complete block
    complete::Int                        # complete blocks; the next one is being filled
    filling::Int                         # samples in the block being filled
    function HistogramAccumulator(npoints::Integer; denominators::Integer = 1)
        npoints >= 1 || throw(ArgumentError("a histogram needs at least one point, got $npoints"))
        denominators in (1, npoints) ||
            throw(ArgumentError("a histogram of $npoints points has 1 or $npoints denominators, got $denominators"))
        return new(zeros(npoints, NBLOCKS), zeros(denominators, NBLOCKS), 1, 0, 0)
    end
end

"""
    add_numerator!(acc::HistogramAccumulator, i, a)

Add `a` to the numerator of point `i` in the current sample. Throws a `BoundsError` for a
point outside `1:npoints` unless called under `@inbounds`.
"""
Base.@propagate_inbounds function add_numerator!(acc::HistogramAccumulator, i::Int, a::Float64)
    @boundscheck checkbounds(acc.numerators, i, 1)
    # bounds: i checked above or by the caller; complete < NBLOCKS between samples, as
    # `end_sample!` merges the blocks when the last one completes
    @inbounds acc.numerators[i, acc.complete + 1] += a
    return acc
end

"""
    add_denominator!(acc::HistogramAccumulator, j, b)

Add `b` to denominator `j` in the current sample: `j = 1` when the points share one
denominator, the point otherwise. Throws a `BoundsError` for a denominator out of range
unless called under `@inbounds`.
"""
Base.@propagate_inbounds function add_denominator!(acc::HistogramAccumulator, j::Int, b::Float64)
    @boundscheck checkbounds(acc.denominators, j, 1)
    # bounds: j checked above or by the caller; complete < NBLOCKS between samples, as
    # `end_sample!` merges the blocks when the last one completes
    @inbounds acc.denominators[j, acc.complete + 1] += b
    return acc
end

"""
    end_sample!(acc::HistogramAccumulator)

Close the current sample: what [`add_numerator!`](@ref PIMC.add_numerator!) and
[`add_denominator!`](@ref PIMC.add_denominator!) added since the last call is one sample. A
sample may add nothing, and then counts with zero numerators and denominators.
"""
function end_sample!(acc::HistogramAccumulator)
    acc.filling += 1
    acc.filling == acc.block_length || return acc
    acc.filling = 0
    acc.complete += 1
    acc.complete == NBLOCKS && merge_blocks!(acc)
    return acc
end

"""
Merge the complete blocks in neighbouring pairs into `NBLOCKS ÷ 2` blocks of twice the
length, and clear the others.
"""
function merge_blocks!(acc::HistogramAccumulator)
    for sums in (acc.numerators, acc.denominators)
        for k in 1:(NBLOCKS ÷ 2), i in axes(sums, 1)
            sums[i, k] = sums[i, 2k - 1] + sums[i, 2k]
        end
        fill!(view(sums, :, (NBLOCKS ÷ 2 + 1):NBLOCKS), 0.0)
    end
    acc.complete = NBLOCKS ÷ 2
    acc.block_length *= 2
    return acc
end

Base.length(acc::HistogramAccumulator) = acc.complete * acc.block_length + acc.filling

"""Number of points of the histogram."""
npoints(acc::HistogramAccumulator) = size(acc.numerators, 1)

"""
Variance of the mean of ca·aᵢ + cb·bⱼ per sample, from the spread of its block means over
the k complete blocks of `acc`: their unbiased variance over k. Needs k ≥ 2, which every run
of at least two samples has.
"""
function batch_means_variance(acc::HistogramAccumulator, i::Int, j::Int, ca::Float64, cb::Float64)
    A, B, k, L = acc.numerators, acc.denominators, acc.complete, acc.block_length
    block(l) = (ca * A[i, l] + cb * B[j, l]) / L
    m = sum(block, 1:k) / k
    return sum(l -> (block(l) - m)^2, 1:k) / ((k - 1) * k)
end

"""
    estimate(acc::HistogramAccumulator) -> (; mean, error)

For every point i, the ratio Rᵢ = ⟨aᵢ⟩/⟨bᵢ⟩ of the means over all samples and its standard
error, as vectors. The error is that of the linearised series (aᵢ - Rᵢ bᵢ)/⟨bᵢ⟩ (delta method,
covariance of numerator and denominator included), from the spread of its means over the k
complete blocks: the naive standard error of k block means, which is the error of the mean
once a block is much longer than the autocorrelation time. k lies between 32 and 63 once the
run has 32 samples, so the pulls (mean - exact)/error of a run long against its
autocorrelation time follow Student's t with k - 1 degrees of freedom, of variance 1.03 to
1.07. A run not much longer than its autocorrelation time reports too small an error; the
block means of the points cannot tell, and the effective sample size of a scalar `estimate`
of the same chain says so. A point whose denominator sums to zero, such as a bin no sample
reached, has mean and error zero. Throws an `ArgumentError` with fewer than two samples, and
when a shared denominator sums to zero, so that no point is defined.
"""
function estimate(acc::HistogramAccumulator)
    n = length(acc)
    n > 1 || throw(ArgumentError("need at least two samples, have $n"))
    A, B = acc.numerators, acc.denominators
    shared = size(B, 1) == 1
    shared && sum(view(B, 1, :)) == 0 && throw(ArgumentError("the shared denominator of the histogram sums to zero"))
    mean, error = zeros(npoints(acc)), zeros(npoints(acc))
    for i in eachindex(mean, error)
        j = shared ? 1 : i
        b = sum(view(B, j, :))
        b == 0 && continue
        R = sum(view(A, i, :)) / b
        mean[i] = R
        error[i] = sqrt(batch_means_variance(acc, i, j, 1.0, -R)) / abs(b / n)
    end
    return (; mean, error)
end

"""
Standard error and effective sample size of the mean of a series of `n` samples with sample
variance `σ²`, whose block sums are numerators and denominators of point 1 of `blocks`,
combined as ca·a + cb·b: the batch-means error, and never less than the naive error σ/√n;
n_eff = σ²/error², or 0 when the error is 0.
"""
function scalar_error(blocks::HistogramAccumulator, σ²::Float64, n::Int, ca::Float64, cb::Float64)
    err = sqrt(max(σ² / n, batch_means_variance(blocks, 1, 1, ca, cb)))
    return err, err > 0 ? σ² / err^2 : 0.0
end

"""
    BinningAccumulator()

Error analysis of a correlated time series in constant memory, by batch means with a
doubling block length, as [`HistogramAccumulator`](@ref) with one point: the samples, less
the first one, are summed into 64 blocks that merge in pairs when full, so the error rests on
32 to 63 block means. The deviations from the first sample keep the variances free of
cancellation, and make them exactly zero for a constant series. Add samples with
`push!(acc, x)` and read them with [`estimate`](@ref) and `length`.
"""
mutable struct BinningAccumulator
    const blocks::HistogramAccumulator  # one point: x - x₁ summed per block
    shift::Float64                      # x₁, the first sample
    total::Float64                      # Σ x
    deviations::Float64                 # Σ (x - x₁)
    squares::Float64                    # Σ (x - x₁)²
    BinningAccumulator() = new(HistogramAccumulator(1), 0.0, 0.0, 0.0, 0.0)
end

function Base.push!(acc::BinningAccumulator, x::Float64)
    length(acc) == 0 && (acc.shift = x)
    y = x - acc.shift
    acc.total += x
    acc.deviations += y
    acc.squares += y * y
    add_numerator!(acc.blocks, 1, y)
    end_sample!(acc.blocks)
    return acc
end

Base.length(acc::BinningAccumulator) = length(acc.blocks)

"""
    estimate(acc::BinningAccumulator) -> (; mean, error, effective_samples)
    estimate(observable) -> (; mean, error, effective_samples)

Mean of all samples, its standard error corrected for autocorrelation by batch means, and the
effective sample size, the number of independent samples that error stands for. For an
observable it is the estimate of its scalar: the energy, the mean square pair distance, the
exchange fraction.

The error is the naive standard error of the means of the 32 to 63 complete blocks
([`BinningAccumulator`](@ref)), and never less than the naive error σ/√n of the n samples, σ²
their sample variance. The effective sample size is n_eff = σ²/error², between 0 and n;
n/n_eff is the statistical inefficiency, 2τ_int for an integrated autocorrelation time τ_int
in samples.

The error is reliable only when n_eff is large. A run not much longer than its
autocorrelation time reports too small an error, and since its blocks are then shorter than
that time, their means are nearly the run's few independent values and n_eff stays near the
32 to 63 blocks. On AR(1) series with a known variance of the mean the pulls
(mean - exact)/error are calibrated above n_eff ≈ 200 and far too wide below n_eff ≈ 40
(test/observables/calibration.jl). A series without fluctuations, such as an exchange
fraction that never changed, reports error 0 and n_eff = 0, never a perfect measurement.
"""
function estimate(acc::BinningAccumulator)
    n = length(acc)
    n > 1 || throw(ArgumentError("need at least two samples, have $n"))
    μ = acc.deviations / n
    σ² = max(acc.squares / n - μ^2, 0.0) * n / (n - 1)
    err, effective_samples = scalar_error(acc.blocks, σ², n, 1.0, 0.0)
    return (; mean = acc.total / n, error = err, effective_samples)
end

"""
    RatioAccumulator()

Error analysis of the ratio ⟨a⟩/⟨b⟩ of the means of two series sampled together, for an
estimator that is a quotient of two averages. Its error is that of the linearised series
(a - R b)/⟨b⟩ with R the ratio (delta method), taken by the batch means of
[`BinningAccumulator`](@ref): the blocks hold a and b, less their first samples, as the
numerator and the denominator of one point of a [`HistogramAccumulator`](@ref). Add samples
with `push!(acc, a, b)` and read them with [`estimate`](@ref) and `length`.
"""
mutable struct RatioAccumulator
    const blocks::HistogramAccumulator  # one point: a - a₁ and b - b₁ summed per block
    shift_a::Float64
    shift_b::Float64
    total_a::Float64                    # Σ a
    total_b::Float64                    # Σ b
    deviations_a::Float64               # Σ (a - a₁)
    deviations_b::Float64               # Σ (b - b₁)
    squares_a::Float64                  # Σ (a - a₁)²
    squares_b::Float64                  # Σ (b - b₁)²
    products::Float64                   # Σ (a - a₁)(b - b₁)
    RatioAccumulator() = new(HistogramAccumulator(1), 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
end

function Base.push!(acc::RatioAccumulator, a::Float64, b::Float64)
    if length(acc) == 0
        acc.shift_a, acc.shift_b = a, b
    end
    ya, yb = a - acc.shift_a, b - acc.shift_b
    acc.total_a += a
    acc.total_b += b
    acc.deviations_a += ya
    acc.deviations_b += yb
    acc.squares_a += ya * ya
    acc.squares_b += yb * yb
    acc.products += ya * yb
    add_numerator!(acc.blocks, 1, ya)
    add_denominator!(acc.blocks, 1, yb)
    end_sample!(acc.blocks)
    return acc
end

Base.length(acc::RatioAccumulator) = length(acc.blocks)

"""The means ⟨a⟩ and ⟨b⟩ of the two series."""
function means(acc::RatioAccumulator)
    n = length(acc)
    return acc.total_a / n, acc.total_b / n
end

"""
Standard error and effective sample size of ca⟨a⟩ + cb⟨b⟩, from the sample variance of the
series ca·a + cb·b and the batch means of its blocks (`scalar_error`). Needs two samples.
"""
function linear_error(acc::RatioAccumulator, ca::Float64, cb::Float64)
    n = length(acc)
    μa, μb = acc.deviations_a / n, acc.deviations_b / n
    va = acc.squares_a / n - μa^2
    vb = acc.squares_b / n - μb^2
    cab = acc.products / n - μa * μb
    σ² = max(ca^2 * va + 2 * ca * cb * cab + cb^2 * vb, 0.0) * n / (n - 1)
    return scalar_error(acc.blocks, σ², n, ca, cb)
end

"""
    estimate(acc::RatioAccumulator) -> (; mean, error, effective_samples)

The ratio R = ⟨a⟩/⟨b⟩ of the means, its standard error and its effective sample size, all
three those of the linearised series (a - R b)/⟨b⟩ under the batch means of
[`BinningAccumulator`](@ref). The error is never less than the naive error σ/√n of that
series; the effective sample size is σ²/error², with σ² the sample variance of the
linearised series, so it means what it means for a single series: n_eff well above 200 for a
calibrated error, and 0 when the error is 0. With a constant b the three are exactly those
of a over b. Throws an `ArgumentError` with fewer than two samples or a zero mean of b.
"""
function estimate(acc::RatioAccumulator)
    n = length(acc)
    n > 1 || throw(ArgumentError("need at least two samples, have $n"))
    ā, b̄ = means(acc)
    b̄ != 0 || throw(ArgumentError("the mean of the denominator is zero"))
    R = ā / b̄
    err, effective_samples = linear_error(acc, 1 / b̄, -R / b̄)
    return (; mean = R, error = err, effective_samples)
end
