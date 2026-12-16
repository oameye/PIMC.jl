# Numerical validation of the derivations in docs/derivations.md: the free bridge sampled by
# levy_bridge! (§3), and the stationarity of Reshape and Displace (§4, §5) with each
# dominating the chain. Permute (§6) runs in detailed_balance_permute.jl. Every exported move needs
# a case in test/helpers/stationarity.jl.
using PathIntegralMonteCarlo, Test, Random
using PathIntegralMonteCarlo: levy_bridge!
include(joinpath(@__DIR__, "..", "helpers", "stationarity.jl"))

# Sums and products of the interior beads of `n` bridges between `y0` and `ym`. A function,
# so that the sampling loop is compiled with concrete types.
function bridge_moments(y0, ym, m, τ, λ, L, n; seed)
    rng = Xoshiro(seed)
    bridge = zeros(2, m + 1)
    sums = zeros(2, m - 1)
    products = zeros(2, m - 1, m - 1)
    for _ in 1:n
        bridge[:, 1] .= y0
        bridge[:, m + 1] .= ym
        levy_bridge!(rng, bridge, L, τ, λ)
        for d in 1:2, k in 1:(m - 1)
            sums[d, k] += bridge[d, k + 1]
            for l in 1:(m - 1)
                products[d, k, l] += bridge[d, k + 1] * bridge[d, l + 1]
            end
        end
    end
    return sums, products
end

@testset "Lévy bridge samples the free bridge" begin
    m, τ, λ, L = 6, 0.1, 0.5, 100.0
    y0, ym = [0.1, -0.2], [0.5, 0.3]
    n = 200_000
    sums, products = bridge_moments(y0, ym, m, τ, λ, L, n; seed = 1)
    for d in 1:2, k in 1:(m - 1)
        mean = sums[d, k] / n
        exact_mean = y0[d] + (k / m) * (ym[d] - y0[d])
        var(k, l) = 2λ * τ * min(k, l) * (m - max(k, l)) / m
        @test abs(mean - exact_mean) < 5 * sqrt(var(k, k) / n)
        for l in 1:(m - 1)
            cov = products[d, k, l] / n - mean * sums[d, l] / n
            # standard error of a sample covariance of two Gaussians
            @test abs(cov - var(k, l)) < 5 * sqrt((var(k, k) * var(l, l) + var(k, l)^2) / n)
        end
    end
end

@testset "Every exported move has a stationarity case" begin
    exported = Set(
        x for x in (getfield(PathIntegralMonteCarlo, n) for n in names(PathIntegralMonteCarlo)) if x isa Type &&
            !isabstracttype(x) && x <: PathIntegralMonteCarlo.AbstractMove
    )
    @test !isempty(exported)
    @test exported ⊆ keys(cases)
end

@testset "$(nameof(T)) leaves the exact distribution invariant" for T in (Reshape, Displace, MultiTryDisplace, EventChainDisplace)
    cases[T]()
end
