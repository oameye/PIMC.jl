using PathIntegralMonteCarlo, Test
using Random: Xoshiro, randn

@testset "Binning accumulator" begin
    rng = Xoshiro(1)
    acc = PathIntegralMonteCarlo.BinningAccumulator()
    for _ in 1:100_000
        push!(acc, 2.0 + randn(rng))
    end
    m, err, n_eff = estimate(acc)
    @test m ≈ 2.0 atol = 5 * err
    @test err ≈ 1 / sqrt(100_000) rtol = 0.3
    @test 0.5 * 100_000 < n_eff <= 100_000     # uncorrelated: nearly every sample counts

    # AR(1) series with correlation ϕ: the blocked error exceeds the naive one by √((1+ϕ)/(1-ϕ))
    ϕ = 0.9
    acc = PathIntegralMonteCarlo.BinningAccumulator()
    x = 0.0
    for _ in 1:400_000
        x = ϕ * x + randn(rng)
        push!(acc, x)
    end
    m, err, n_eff = estimate(acc)
    naive = sqrt(1 / (1 - ϕ^2) / 400_000)
    @test err / naive ≈ sqrt((1 + ϕ) / (1 - ϕ)) rtol = 0.25
    @test n_eff ≈ 400_000 * (1 - ϕ) / (1 + ϕ) rtol = 0.5   # n over the statistical inefficiency
end

@testset "Few samples report at least the naive error" begin
    acc = PathIntegralMonteCarlo.BinningAccumulator()
    for x in (1.0, 3.0, 2.0, 5.0, 4.0)
        push!(acc, x)
    end
    m, err, n_eff = estimate(acc)
    @test m == 3.0
    @test err ≈ sqrt(2.5 / 5)          # sample variance 2.5 over 5 samples
    @test n_eff ≈ 5
end

# A series that never changed carries no information about its error: error and effective
# sample size are both zero, also when rounding of a sum of squares would leave a remainder.
@testset "A constant series has no effective samples" for x in (0.0, 2 / 3, -1.7)
    acc = PathIntegralMonteCarlo.BinningAccumulator()
    foreach(_ -> push!(acc, x), 1:3000)
    e = estimate(acc)
    @test e.mean ≈ x atol = 1.0e-13
    @test e.error == 0
    @test e.effective_samples == 0
end

# The ratio estimate reads the linearised series (a - R b)/⟨b⟩: with a constant denominator
# that is a/b itself, so mean, error and effective sample size are those of a over b.
@testset "Ratio accumulator with a constant denominator" begin
    rng = Xoshiro(3)
    ratio, numerator = PathIntegralMonteCarlo.RatioAccumulator(), PathIntegralMonteCarlo.BinningAccumulator()
    x = 0.0
    for _ in 1:100_000
        x = 0.8 * x + randn(rng)
        push!(ratio, 1.0 + x, 4.0)
        push!(numerator, 1.0 + x)
    end
    r, a = estimate(ratio), estimate(numerator)
    @test keys(r) == (:mean, :error, :effective_samples)
    @test r.mean ≈ a.mean / 4 rtol = 1.0e-12
    @test r.error ≈ a.error / 4 rtol = 1.0e-8
    @test r.effective_samples ≈ a.effective_samples rtol = 1.0e-8
end

# Independent white-noise numerator and denominator: every sample of a - R b is
# independent, so nearly every sample counts, and the error is the delta-method one.
@testset "Ratio accumulator of uncorrelated series" begin
    rng = Xoshiro(4)
    acc = PathIntegralMonteCarlo.RatioAccumulator()
    n = 100_000
    for _ in 1:n
        push!(acc, 1.0 + 0.5 * randn(rng), 2.0 + 0.3 * randn(rng))
    end
    R, err, n_eff = estimate(acc)
    @test R ≈ 0.5 atol = 5 * err
    @test err ≈ sqrt((0.5^2 + R^2 * 0.3^2) / n) / 2 rtol = 0.3
    @test 0.5 * n < n_eff <= n
end
