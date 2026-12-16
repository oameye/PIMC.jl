# Are the error bars of `distribution` right? Every point of a histogram or profile is a
# ratio of two averages, and its error is that of the ratio from batch means over 32 to 63
# blocks (`HistogramAccumulator`). The points of one histogram are correlated, so each
# replica contributes the pull (value - exact)/error of one point only, chosen by the
# replica's index before anything is sampled: the pulls of different replicas are independent,
# and their mean and mean square are tested as in test/observables/calibration.jl. The
# accumulator is tested on correlated series with exact bin probabilities, the observables on
# chains with exact finite-M references. Errors that ignore the autocorrelation are too small,
# and the same test rejects them.
using PathIntegralMonteCarlo, Test
using PathIntegralMonteCarlo: HistogramAccumulator, add_numerator!, add_denominator!, end_sample!, observe!
using LinearAlgebra: diag
using Random: Xoshiro, randn
using SpecialFunctions: erf
include(joinpath(@__DIR__, "..", "helpers", "distributions.jl"))
include(joinpath(@__DIR__, "..", "helpers", "worm_references.jl"))
include(joinpath(@__DIR__, "..", "..", "workloads", "workloads.jl"))

@testset "HistogramAccumulator contract" begin
    @test_throws ArgumentError HistogramAccumulator(0)
    @test_throws ArgumentError HistogramAccumulator(4; denominators = 2)
    acc = HistogramAccumulator(3)
    @test_throws ArgumentError estimate(acc)
    add_numerator!(acc, 1, 2.0)
    add_denominator!(acc, 1, 1.0)
    end_sample!(acc)
    @test_throws ArgumentError estimate(acc)       # one sample
    @test_throws BoundsError add_numerator!(acc, 4, 1.0)
    # a shared denominator that sums to zero leaves no point defined
    empty = HistogramAccumulator(2)
    foreach(_ -> end_sample!(empty), 1:10)
    @test_throws ArgumentError estimate(empty)
    # every sample of the run counts in the mean, through every merge of the blocks, and a
    # series without fluctuations has error zero
    acc = HistogramAccumulator(2)
    for t in 1:1000
        add_numerator!(acc, 1, 3.0)
        add_numerator!(acc, 2, Float64(t))
        add_denominator!(acc, 1, 2.0)
        end_sample!(acc)
    end
    @test length(acc) == 1000
    e = estimate(acc)
    @test keys(e) == (:mean, :error)
    @test e.mean ≈ [1.5, 1001 / 4] rtol = 1.0e-14
    @test e.error[1] == 0
    @test e.error[2] > 0
    # with a denominator per point, a point no sample reached has value and error zero
    acc = HistogramAccumulator(2; denominators = 2)
    for t in 1:100
        add_numerator!(acc, 1, Float64(t))
        add_denominator!(acc, 1, 1.0)
        end_sample!(acc)
    end
    e = estimate(acc)
    @test e.mean ≈ [50.5, 0.0] && e.error[2] == 0
    # the mean and the error rest on the same samples: a point reached only in the block
    # being filled, here the last 10 of 10001 samples, is not resolved by the run
    acc = HistogramAccumulator(2)
    n = 10_001
    for t in 1:n
        add_numerator!(acc, 1, 1.0)
        t > n - 10 && add_numerator!(acc, 2, 1.0)
        add_denominator!(acc, 1, 1.0)
        end_sample!(acc)
    end
    e = estimate(acc)
    @test e.mean ≈ [1.0, 10 / n] rtol = 1.0e-14
    @test e.error[1] == 0
    @test e.error[2] > e.mean[2]
    # a histogram holds at most 10⁶ points, and a grid is refused before its size overflows
    @test_throws ArgumentError HistogramAccumulator(10^6 + 1)
    s = System(NoPotential(); N = 1, M = 4, β = 1.0, L = 2.0, dim = 3, seed = 1)
    @test_throws ArgumentError Density(s; nbins = 101)
    @test_throws ArgumentError WindingSuperfluidFraction(s, Cells(101))
    @test_throws ArgumentError Density(s; nbins = typemax(Int) ÷ 2)
end

@testset "Histogram covariance" begin
    acc = HistogramAccumulator(2)
    for (a, b) in ((1.0, 4.0), (2.0, 3.0), (3.0, 2.0), (4.0, 1.0))
        add_numerator!(acc, 1, a)
        add_numerator!(acc, 2, b)
        add_denominator!(acc, 1, 1.0)
        end_sample!(acc)
    end
    C = covariance(acc; points = [2, 1])
    @test C ≈ [5 / 12 -5 / 12; -5 / 12 5 / 12]
    @test C == transpose(C)
    @test diag(C) ≈ estimate(acc).error[[2, 1]] .^ 2
    @test_throws BoundsError covariance(acc; points = [3])

    acc = HistogramAccumulator(2; denominators = 2)
    for t in 1:11
        add_numerator!(acc, 1, Float64(t + isodd(t)))
        add_numerator!(acc, 2, Float64(2t - isodd(t)))
        add_denominator!(acc, 1, Float64(t))
        add_denominator!(acc, 2, Float64(2t))
        end_sample!(acc)
    end
    C = covariance(acc; points = [1, 2])
    @test diag(C) ≈ estimate(acc).error .^ 2
    @test C ≈ transpose(C)

    s = System(NoPotential(); N = 1, M = 4, β = 1.0, L = 2.0, seed = 2)
    d = Density(s; nbins = 2)
    observe!(d, s)
    observe!(d, s)
    C = covariance(d; points = [1, 4])
    @test size(C) == (2, 2)
    @test diag(C) ≈ distribution(d).error[[1, 4]] .^ 2
end

# The points of `covariance` are the linear indices of `distribution(o).mean`, whatever the
# shape or storage of the distribution: the two worm workloads hold the matrices of
# GreensFunction and of RegionDensityMatrix, which is stored packed, in shells and in cells.
@testset "Covariance reads the points of the distribution: $(nameof(build))" for build in (WORKLOADS.worm_N4_M16, WORKLOADS.worm_free_N4_M8)
    s, moves, observables = build()
    measure!(s, moves, observables; steps = 300)
    for o in observables
        hasmethod(covariance, Tuple{typeof(o)}) && sample_count(o) > 1 || continue
        (; error) = distribution(o)
        points = unique([1, length(error), (length(error) + 1) ÷ 2, min(2, length(error))])
        C = covariance(o; points)
        @test C == transpose(C)
        @test diag(C) ≈ vec(error)[points] .^ 2
    end
end

# The default grid of Density holds at most 10⁴ points, whatever the dimension, so that its 64
# block histograms stay small; an explicit nbins is used as given.
@testset "Density bounds its default grid, $(dim)D" for (dim, nbins) in ((1, 100), (2, 100), (3, 21))
    s = System(NoPotential(); N = 1, M = 4, β = 1.0, L = 2.0, dim, seed = 1)
    d, explicit = Density(s), Density(s; nbins = 4)
    foreach(_ -> (observe!(d, s); observe!(explicit, s)), 1:2)
    @test length(distribution(d).axis) == nbins
    @test length(distribution(d).mean) == nbins^dim <= 10^4
    @test length(distribution(explicit).mean) == 4^dim
end

# White noise: the block means are independent at every block length, so the error of the
# mean of n samples is σ/√n up to the scatter of 32 to 63 block variances.
@testset "HistogramAccumulator of white noise" begin
    rng = Xoshiro(5)
    acc = HistogramAccumulator(1)
    n = 100_000
    for _ in 1:n
        add_numerator!(acc, 1, 1.0 + randn(rng))
        add_denominator!(acc, 1, 2.0)
        end_sample!(acc)
    end
    e = estimate(acc)
    @test only(e.error) ≈ 1 / (2 * sqrt(n)) rtol = 0.3
    @test only(e.mean) ≈ 0.5 atol = 5 * only(e.error)
end

normal_cdf_unit(x) = (1 + erf(x / sqrt(2))) / 2
unit_density(x) = exp(-x^2 / 2) / sqrt(2π)

# Stationary AR(1) series x' = ϕx + ξ, σ² = 1/(1 - ϕ²), binned on `edges` in units of σ.
# `ratio = false`: point i is the probability of bin i, a shared denominator of one per
# sample, against the normal bin probability. `ratio = true`: point i is the mean of
# y = x + u over the samples with x in bin i, u an independent AR(1) series, a denominator per
# point, against the conditional mean of the normal distribution in the bin. Replica r
# reports the pull of bin `mod1(r, nbins)`; with `ratio = false` also the pull with the
# naive error √(p(1 - p)/n) of independent samples.
function ar1_histogram_pulls(ϕ, n, replicas; seed, ratio, edges = -2.0:0.5:2.0)
    rng = Xoshiro(seed)
    σ = 1 / sqrt(1 - ϕ^2)
    nbins = length(edges) - 1
    bin(x) = (k = searchsortedlast(edges, x / σ); 1 <= k <= nbins ? k : 0)
    probability(i) = normal_cdf_unit(edges[i + 1]) - normal_cdf_unit(edges[i])
    conditional_mean(i) = σ * (unit_density(edges[i]) - unit_density(edges[i + 1])) / probability(i)
    pull, naive = Float64[], Float64[]
    for r in 1:replicas
        acc = ratio ? HistogramAccumulator(nbins; denominators = nbins) : HistogramAccumulator(nbins)
        x, u = σ * randn(rng), σ * randn(rng)
        for _ in 1:n
            x, u = ϕ * x + randn(rng), ϕ * u + randn(rng)
            k = bin(x)
            if ratio
                k > 0 && (add_numerator!(acc, k, x + u); add_denominator!(acc, k, 1.0))
            else
                k > 0 && add_numerator!(acc, k, 1.0)
                add_denominator!(acc, 1, 1.0)
            end
            end_sample!(acc)
        end
        i = mod1(r, nbins)
        e = estimate(acc)
        exact = ratio ? conditional_mean(i) : probability(i)
        push!(pull, (e.mean[i] - exact) / e.error[i])
        ratio || push!(naive, (e.mean[i] - exact) / sqrt(e.mean[i] * (1 - e.mean[i]) / n))
    end
    return (; pull, naive)
end

@testset "Histogram errors of a correlated series are calibrated, $name" for (name, ratio, seed) in
    (("bin probabilities", false, 11), ("conditional means, a denominator per bin", true, 12))
    # ϕ = 0.95: x has a statistical inefficiency of 39, and a run of 32,768 samples holds
    # about 840 of its correlation times
    series = ar1_histogram_pulls(0.95, 32_768, 1000; seed, ratio)
    @info "AR(1) histogram pulls, $name" variance = pull_variance(series.pull) mean = pull_mean(series.pull)
    @test calibrated(series.pull)
    @test unbiased(series.pull)
    if !ratio
        # the error of independent samples ignores the autocorrelation and is far too small
        @info "AR(1) histogram pulls with the naive error" variance = pull_variance(series.naive)
        @test !calibrated(series.naive)
        @test pull_variance(series.naive) > 4
    end
end

"""
The density of one bin of the histogram of `Density`, per sample, with its naive error: the
standard error of the mean of the samples as if they were independent.
"""
mutable struct NaiveBin
    const bin::Int
    const nbins::Int
    const L::Float64
    n::Int
    sum::Float64
    squares::Float64
end
NaiveBin(bin, nbins, L) = NaiveBin(bin, nbins, L, 0, 0.0, 0.0)
function PathIntegralMonteCarlo.observe!(o::NaiveBin, s::System)
    Δ = o.L / o.nbins
    x = positions(s)
    beads = count(v -> clamp(floor(Int, (v + o.L / 2) / Δ), 0, o.nbins - 1) + 1 == o.bin, view(x, 1, :, :))
    value = beads / (nslices(s) * Δ)
    o.n += 1
    o.sum += value
    o.squares += value^2
    return nothing
end
naive_error(o::NaiveBin) = sqrt((o.squares / o.n - (o.sum / o.n)^2) / (o.n - 1))

# Three ideal bosons in a one-dimensional trap: the density is a mixture of Gaussians, one per
# permutation-cycle length, and the cycle-length fractions follow from the cycle recursion,
# both exact at finite M (test/helpers/distributions.jl). A sample is taken at every step, so
# consecutive samples are strongly correlated.
@testset "Density and permutation cycles of trapped bosons over 100 seeds" begin
    β, M, N, L, nbins = 2.0, 8, 3, 16.0, 32
    Δ = L / nbins
    edges = range(-L / 2, L / 2; length = nbins + 1)
    density = N .* trapped_boson_bin_probabilities(edges, β, M, 1, N) ./ Δ
    _, fractions = trapped_boson_cycles(β, M, 1, N)
    core = 13:20          # the bins within 2 of the centre, which hold most of the density
    pulls_density, pulls_naive, pulls_cycles = Float64[], Float64[], Float64[]
    for r in 1:100
        s = System(HarmonicTrap(1.0); N, M, β, L, dim = 1, λ = 0.5, seed = 5000 + r, initial_extent = 2.0)
        moves = canonical_moves(s)
        thermalise!(s, moves; steps = 5_000)
        i = core[mod1(r, length(core))]
        d, c, naive = Density(s; nbins), PermutationCycles(s), NaiveBin(i, nbins, L)
        measure!(s, moves, (d, c, naive); steps = 40_000, every = 1)
        n = distribution(d)
        push!(pulls_density, (n.mean[i] - density[i]) / n.error[i])
        push!(pulls_naive, (n.mean[i] - density[i]) / naive_error(naive))
        k = mod1(r, N)
        cycles = distribution(c)
        push!(pulls_cycles, (cycles.mean[k] - fractions[k]) / cycles.error[k])
    end
    @info "trapped bosons, density" variance = pull_variance(pulls_density) mean = pull_mean(pulls_density) naive_variance = pull_variance(pulls_naive)
    @info "trapped bosons, cycle fractions" variance = pull_variance(pulls_cycles) mean = pull_mean(pulls_cycles)
    @test calibrated(pulls_density)
    @test unbiased(pulls_density)
    @test calibrated(pulls_cycles)
    @test unbiased(pulls_cycles)
    @test !calibrated(pulls_naive)
end

# G-sector estimators: every point is the ratio of a sum over open worms to a count of closed
# configurations, or to their particle number. G(k, gτ) of two bosons in a trap on a torus at
# the shells |n| ≤ 2 and every gap, 12 points, and n(r) of three free bosons on a ring,
# against their exact finite-M values (test/helpers/worm_references.jl).
@testset "Green's function and one-body density matrix over 100 seeds" begin
    β, M, L, d, N, mbar = 3.0, 6, 3.0, 2, 2, 3
    G = ring_trap_greens_function(β, M, L, d, N; mbar, nmax = 2)
    pulls_G = map(1:100) do r
        s = System(HarmonicTrap(1.0); N, M, β, L, dim = d, λ = 0.5, seed = 6000 + r)
        moves = (OpenClose(mbar; sector_weight = 0.2), AdvanceRecede(2), Swap(3), Reshape(3), Displace(0.5))
        measure!(s, moves, (); steps = 20_000)
        o = GreensFunction(s, moves; nmax = 2)
        measure!(s, moves, (o,); steps = 50_000, every = 1)
        i = mod1(r, length(G))
        e = distribution(o)
        (e.mean[i] - G[i]) / e.error[i]
    end
    β, M, L, λ, N, nbins = 1.0, 4, 2.5, 0.5, 3, 10
    exact = free_ring_density_matrix(β, M, L, λ, N; nbins, rmax = L / 2)
    pulls_n = map(1:100) do r
        s = System(NoPotential(); N, M, β, L, λ, dim = 1, seed = 7000 + r)
        moves = (OpenClose(M - 1; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))
        measure!(s, moves, (); steps = 20_000)
        o = OneBodyDensityMatrix(s, moves; nbins)
        measure!(s, moves, (o,); steps = 50_000, every = 1)
        i = mod1(r, nbins)
        e = distribution(o)
        (e.mean[i] - exact[i]) / e.error[i]
    end
    @info "Green's function" variance = pull_variance(pulls_G) mean = pull_mean(pulls_G)
    @info "one-body density matrix" variance = pull_variance(pulls_n) mean = pull_mean(pulls_n)
    @test calibrated(pulls_G)
    @test unbiased(pulls_G)
    @test calibrated(pulls_n)
    @test unbiased(pulls_n)
end
