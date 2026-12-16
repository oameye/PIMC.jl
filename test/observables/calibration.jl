# Are the reported error bars right? Many independent runs are compared with exact values:
# the pulls (estimate - exact)/error must have zero mean and unit variance. The blocking
# accumulator is tested on series with a known variance of the mean, and the observables on
# chains with exact finite-M references. A run too short for its autocorrelation time reports
# too small an error; its effective sample size says so.
#
# Sensitivity: a test fails with even odds when the pull variance leaves its interval, that
# is when the reported error is off by the factor 1/√(bound). For the 100 seeds of a chain
# the interval is (0.44, 2.08): an error 31 % too small or 50 % too large. For the 600 pooled
# energies it is (0.64, 1.59): 21 % and 25 %. For 1000 AR(1) replicas it is (0.67, 1.52):
# 19 % and 22 %. The mean pull detects a common bias of 0.37, 0.15 and 0.12 errors.
using PathIntegralMonteCarlo, Test
using Random: Xoshiro, randn
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))   # includes calibration.jl

# Stationary AR(1) series x' = ϕx + ξ. Its statistical inefficiency is R = (1+ϕ)/(1-ϕ) and
# the variance of the mean of n samples is σ²/n · [1 + 2 Σₖ (1 - k/n) ϕᵏ], σ² = 1/(1-ϕ²).
function ar1(ϕ, n, replicas; seed)
    rng = Xoshiro(seed)
    σ = 1 / sqrt(1 - ϕ^2)
    exact_error = σ * sqrt((1 + 2 * sum((1 - k / n) * ϕ^k for k in 1:(n - 1); init = 0.0)) / n)
    pull, ratio, effective = Float64[], Float64[], Float64[]
    for _ in 1:replicas
        acc = PathIntegralMonteCarlo.BinningAccumulator()
        x = σ * randn(rng)
        for _ in 1:n
            x = ϕ * x + randn(rng)
            push!(acc, x)
        end
        est = estimate(acc)
        push!(pull, est.mean / est.error)
        push!(ratio, est.error / exact_error)
        push!(effective, est.effective_samples)
    end
    return (; pull, ratio, effective)
end

@testset "Blocked errors are calibrated when the run is long (ϕ = $ϕ, n = $n)" for (ϕ, n, seed) in
    ((0.0, 2048, 1), (0.95, 16384, 3))   # 2048 and 420 times R
    series = ar1(ϕ, n, 1000; seed)
    mean_ratio = sum(series.ratio) / length(series.ratio)
    @info "AR(1) pulls" ϕ n variance = pull_variance(series.pull) mean = pull_mean(series.pull) error_over_exact = mean_ratio
    @test calibrated(series.pull)
    @test unbiased(series.pull)
    @test 0.9 < mean_ratio < 1.12
    @test count(>(200), series.effective) > 0.95 * length(series.effective)
end

@testset "A run too short for its correlation reports too small an error, and few effective samples" begin
    short = ar1(0.95, 195, 1000; seed = 4)     # 5 times R
    mean_ratio = sum(short.ratio) / length(short.ratio)
    @info "short AR(1) series" variance = pull_variance(short.pull) error_over_exact = mean_ratio
    @test !calibrated(short.pull)
    @test mean_ratio < 0.5
    # A level counts only with 32 blocks, so an unconverged error stands for few samples.
    @test count(<(64), short.effective) > 0.99 * length(short.effective)
end

# Series of every length from 32 to 8192 samples at R = 19, sorted by the effective sample
# size they report: the error is calibrated above 200 and far too small below 40.
@testset "The effective sample size tells a calibrated error from an unreliable one" begin
    pull, effective = Float64[], Float64[]
    for (i, n) in enumerate(round.(Int, exp2.(range(5, 13; length = 17))))
        series = ar1(0.9, n, 200; seed = 100 + i)
        append!(pull, series.pull)
        append!(effective, series.effective)
    end
    reliable, unreliable = pull[effective .>= 200], pull[effective .< 40]
    @info "AR(1) pulls by effective sample size" above_200 = (length(reliable), pull_variance(reliable)) below_40 = (length(unreliable), pull_variance(unreliable))
    @test length(reliable) > 300 && length(unreliable) > 300
    @test calibrated(reliable)
    @test unbiased(reliable)
    @test pull_variance(unreliable) > 4
end

const SEEDS = 1:100
trap(N; β, M) = seed -> System(HarmonicTrap(1.0); N, M, β, L = 200.0, dim = 2, λ = 0.5, seed, initial_extent = 2.0)
pair(κ; β, M) = seed -> System(HarmonicTrap(1.0), HarmonicInteraction(κ); N = 2, M, β, L = 200.0, dim = 2, λ = 0.5, seed, initial_extent = 2.0)
torus(N; β, M, L) = seed -> System(NoPotential(); N, M, β, L, λ = 0.5, seed)

energies(s) = (ThermodynamicEnergy(s), VirialEnergy(s))
energies_and_cycles(s) = (ThermodynamicEnergy(s), VirialEnergy(s), PermutationCycles(s))
energy_and_cycles(s) = (ThermodynamicEnergy(s), PermutationCycles(s))

# Two bosons with a harmonic pair under worm moves include seeds 1198 and 1331, whose sector
# weight once collapsed during thermalisation and froze the permutations (issue 70).
const PAIR_WORM_SEEDS = [1101:1199; 1331]

# name, system, moves, observables, labels and exact values of the observables, seeds, and
# measured steps, which give an effective sample size of a few hundred in every observable.
# Every chain thermalises for 2,000 steps; a thermalisation that leaves an unsettled sector
# weight throws and fails the test. None did over 13,700 worm chains of these systems with
# thermalisations of 1,000 to 5,000 steps.
function cases()
    E1 = exact_energy_1(1.0, 10, 2)
    E2, x2 = exact_energy_2(1.0, 10, 2; κ = 2.0, bosons = true), exchange_probability(1.0, 10, 2, 2.0)
    E3, f3 = trapped_bosons(1.5, 12, 2, 3)
    E4, f4 = free_bosons(1.0, 4.0, 0.5, 2, 4)
    return (
        (
            "one particle in the trap, canonical moves", trap(1; β = 1.0, M = 10), canonical_moves, energies,
            ("thermodynamic energy", "virial energy"), (E1, E1), SEEDS, 12_000,
        ),
        (
            "two bosons with a harmonic pair, canonical moves", pair(2.0; β = 1.0, M = 10), canonical_moves, energies_and_cycles,
            ("thermodynamic energy", "virial energy", "exchange fraction"), (E2, E2, x2), SEEDS, 16_000,
        ),
        (
            "three bosons in the trap, worm moves", trap(3; β = 1.5, M = 12), worm_moves, energies_and_cycles,
            ("thermodynamic energy", "virial energy", "exchange fraction"), (E3, E3, 1 - f3[1]), SEEDS, 48_000,
        ),
        (
            "four free bosons on the torus, worm moves", torus(4; β = 1.0, M = 16, L = 4.0), worm_moves, energy_and_cycles,
            ("thermodynamic energy", "exchange fraction"), (E4, 1 - f4[1]), SEEDS, 36_000,
        ),
        (
            "two bosons with a harmonic pair, worm moves", pair(2.0; β = 1.0, M = 10), worm_moves, energy_and_cycles,
            ("thermodynamic energy", "exchange fraction"), (E2, x2), PAIR_WORM_SEEDS, 32_000,
        ),
        (
            "four free bosons on the torus, canonical moves", torus(4; β = 1.0, M = 16, L = 4.0), canonical_moves, energy_and_cycles,
            ("thermodynamic energy", "exchange fraction"), (E4, 1 - f4[1]), SEEDS, 20_000,
        ),
    )
end

# The thermodynamic energy of every system; the systems are independent, so these pool.
pooled = Float64[]

@testset "Error bars are calibrated over $(length(seeds)) seeds: $name" for (name, build, moves, observables, labels, exact, seeds, steps) in cases()
    runs = estimates(build, moves, observables; seeds, thermalisation = 2_000, steps)
    for (label, e, x) in zip(labels, runs, exact)
        p, n = pulls(e, x), [r.effective_samples for r in e]
        @info "$name, $label" variance = pull_variance(p) mean = pull_mean(p) largest = maximum(abs, p) effective_samples = extrema(n)
        @test calibrated(p)
        @test unbiased(p)
        @test minimum(n) > 64          # no run is in the unreliable regime
    end
    append!(pooled, pulls(first(runs), first(exact)))
end

@testset "Thermodynamic energy pulls of all systems together" begin
    @info "pooled" runs = length(pooled) variance = pull_variance(pooled) mean = pull_mean(pooled) interval = variance_interval(length(pooled))
    @test calibrated(pooled)
    @test unbiased(pooled)
end

# The exchange fraction mixes slowly when permutations are rarely proposed. Over 200 samples
# its blocked error is far too small, and the effective sample size of every run says so; a
# chain that never exchanged reports a zero error with no effective samples.
@testset "A slowly mixing exchange fraction on a short run" begin
    rare_permute(s) = (Displace(1.0), Reshape(5), Permute(5; weight = 0.02))
    x2 = exchange_probability(1.0, 10, 2, 2.0)
    _, _, C = estimates(pair(2.0; β = 1.0, M = 10), rare_permute, energies_and_cycles; seeds = SEEDS, thermalisation = 2_000, steps = 2_000)
    with_error = filter(r -> r.error > 0, C)
    p = pulls(with_error, x2)
    @info "rare Permute, 2,000 steps" variance = pull_variance(p) without_error = length(C) - length(with_error) effective_samples = extrema(r.effective_samples for r in C)
    @test !calibrated(p)
    @test all(r -> r.effective_samples < 200, C)
    @test all(r -> r.error > 0 || r.effective_samples == 0, C)
end
