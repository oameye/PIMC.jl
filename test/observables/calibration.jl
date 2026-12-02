# Are the reported error bars right? Many independent runs are compared with exact values:
# the pulls (estimate - exact)/error must have zero mean and unit variance. The blocking
# accumulator is tested on series with a known variance of the mean, and the observables on
# chains with exact finite-M references. Runs too short for their autocorrelation time
# report too small an error (issue 71); those cases are recorded as broken.
using PIMC, Test
using Random: Xoshiro, randn
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "calibration.jl"))

# Stationary AR(1) series x' = ϕx + ξ. Its statistical inefficiency is R = (1+ϕ)/(1-ϕ) and
# the variance of the mean of n samples is σ²/n · [1 + 2 Σₖ (1 - k/n) ϕᵏ], σ² = 1/(1-ϕ²).
function ar1(ϕ, n, replicas; seed)
    rng = Xoshiro(seed)
    σ = 1 / sqrt(1 - ϕ^2)
    exact_error = σ * sqrt((1 + 2 * sum((1 - k / n) * ϕ^k for k in 1:(n - 1))) / n)
    pull, ratio, independent = Float64[], Float64[], Float64[]
    for _ in 1:replicas
        acc = PIMC.BinningAccumulator()
        x, s1, s2 = σ * randn(rng), 0.0, 0.0
        for _ in 1:n
            x = ϕ * x + randn(rng)
            push!(acc, x)
            s1 += x
            s2 += x^2
        end
        est = estimate(acc)
        naive = sqrt((s2 / n - (s1 / n)^2) / (n - 1))
        push!(pull, est.mean / est.error)
        push!(ratio, est.error / exact_error)
        push!(independent, n * (naive / est.error)^2)   # samples the reported error stands for
    end
    return (; pull, ratio, independent)
end

@testset "Blocked errors are calibrated when the run is long (ϕ = $ϕ, n = $n)" for (ϕ, n, seed) in
    ((0.0, 4096, 1), (0.9, 8192, 2), (0.99, 65536, 3))   # 4096, 431 and 329 times R
    series = ar1(ϕ, n, 1000; seed)
    mean_ratio = sum(series.ratio) / length(series.ratio)
    @info "AR(1) pulls" ϕ n variance = pull_variance(series.pull) mean = pull_mean(series.pull) error_over_exact = mean_ratio
    @test calibrated(series.pull)
    @test unbiased(series.pull)
    @test 0.9 < mean_ratio < 1.12
end

@testset "A run too short for its correlation reports too small an error" begin
    short = ar1(0.99, 1024, 1000; seed = 4)    # 5 times R
    long = ar1(0.99, 65536, 1000; seed = 5)    # 329 times R
    mean_ratio = sum(short.ratio) / length(short.ratio)
    @info "short AR(1) series" variance = pull_variance(short.pull) error_over_exact = mean_ratio
    @test_broken calibrated(short.pull)        # issue 71: the error is about a third of the true one
    @test mean_ratio < 0.5
    # What gives the short run away: a level counts only with 32 blocks, so an unconverged
    # error stands for few independent samples, a converged one for many.
    @test count(<(100), short.independent) > 0.99 * length(short.independent)
    @test count(>(100), long.independent) > 0.99 * length(long.independent)
end

const SEEDS = 1:120
trap(N; β, M) = seed -> System(HarmonicTrap(1.0); N, M, β, L = 200.0, dim = 2, λ = 0.5, seed, initial_extent = 2.0)
pair(κ; β, M) = seed -> System(HarmonicTrap(1.0), HarmonicPair(κ); N = 2, M, β, L = 200.0, dim = 2, λ = 0.5, seed, initial_extent = 2.0)
torus(N; β, M, L) = seed -> System(NoPotential(); N, M, β, L, λ = 0.5, seed)

energies(s) = (ThermodynamicEnergy(s), VirialEnergy(s))
energies_and_cycles(s) = (ThermodynamicEnergy(s), VirialEnergy(s), PermutationCycles(s))
energy_and_cycles(s) = (ThermodynamicEnergy(s), PermutationCycles(s))

# name, system, moves, observables, labels and exact values of the observables
function cases()
    E1 = exact_energy_1(1.0, 10, 2)
    E2, x2 = exact_energy_2(1.0, 10, 2; κ = 2.0, bosons = true), exchange_probability(1.0, 10, 2, 2.0)
    E3, f3 = trapped_bosons(1.5, 12, 2, 3)
    E4, f4 = free_bosons(1.0, 4.0, 0.5, 2, 4)
    return (
        (
            "one particle in the trap, canonical moves", trap(1; β = 1.0, M = 10), canonical_moves, energies,
            ("thermodynamic energy", "virial energy"), (E1, E1),
        ),
        (
            "two bosons with a harmonic pair, canonical moves", pair(2.0; β = 1.0, M = 10), canonical_moves, energies_and_cycles,
            ("thermodynamic energy", "virial energy", "exchange fraction"), (E2, E2, x2),
        ),
        (
            "three bosons in the trap, worm moves", trap(3; β = 1.5, M = 12), worm_moves, energies_and_cycles,
            ("thermodynamic energy", "virial energy", "exchange fraction"), (E3, E3, 1 - f3[1]),
        ),
        (
            "four free bosons on the torus, worm moves", torus(4; β = 1.0, M = 16, L = 4.0), worm_moves, energy_and_cycles,
            ("thermodynamic energy", "exchange fraction"), (E4, 1 - f4[1]),
        ),
    )
end

# The thermodynamic energy of every system; the systems are independent, so these pool.
pooled = Float64[]

@testset "Error bars are calibrated over $(length(SEEDS)) seeds: $name" for (name, build, moves, observables, labels, exact) in cases()
    p = pulls(build, moves, observables, exact; seeds = SEEDS, thermalisation = 10_000, steps = 40_000)
    for (label, x) in zip(labels, p)
        @info "$name, $label" variance = pull_variance(x) mean = pull_mean(x) largest = maximum(abs, x)
        @test calibrated(x)
        @test unbiased(x)
    end
    append!(pooled, first(p))
end

@testset "Thermodynamic energy pulls of all systems together" begin
    @info "pooled" runs = length(pooled) variance = pull_variance(pooled) mean = pull_mean(pooled) interval = variance_interval(length(pooled))
    @test calibrated(pooled)
    @test unbiased(pooled)
end

# The exchange fraction mixes slowly when permutations are rarely proposed. Over 200 samples
# its blocked error is far too small: the same defect as the short series above (issue 71).
@testset "A slowly mixing exchange fraction on a short run" begin
    rare_permute(s) = (Displace(1.0), Reshape(5), Permute(5; weight = 0.02))
    x2 = exchange_probability(1.0, 10, 2, 2.0)
    (p,) = pulls(pair(2.0; β = 1.0, M = 10), rare_permute, s -> (PermutationCycles(s),), (x2,); seeds = SEEDS, thermalisation = 10_000, steps = 2_000)
    finite = filter(isfinite, p)               # a chain that never exchanged reports a zero error
    @info "rare Permute, 2,000 steps" variance = pull_variance(finite) without_error = length(p) - length(finite)
    @test_broken length(finite) == length(p) && calibrated(p)
end
