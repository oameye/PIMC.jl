# The one-dimensional contact pair action against references that do not use its closed
# form: the eigenstate sum of the relative coordinate (test/helpers/lieb_liniger.jl), a
# central difference in τ for the derivative, and the closed form in 512-bit arithmetic where
# double precision cancels (docs/derivations.md §18).
using PIMC, Test
using PIMC: pair_action, pair_action_derivative, prepare_interaction, hard_core_radius, interaction_range, is_exact_propagator
using SpecialFunctions: erfcx
include(joinpath(@__DIR__, "..", "helpers", "lieb_liniger.jl"))

const λ, τ = 0.5, 0.1
const σ = 2λ * τ
link(x, x′) = (x^2, x′^2, (x - x′)^2)

@testset "construction" begin
    @test_throws ArgumentError LiebLinigerInteraction(0.0)
    @test_throws ArgumentError LiebLinigerInteraction(-1.0)
    @test_throws ArgumentError LiebLinigerInteraction(NaN)
    @test LiebLinigerInteraction(Inf) isa LiebLinigerInteraction
    @test_throws ArgumentError prepare_interaction(LiebLinigerInteraction(1.0), 2, τ, λ)
    @test_throws ArgumentError System(NoPotential(), LiebLinigerInteraction(1.0); N = 2, M = 10, β = 1.0, L = 4.0)
    U = LiebLinigerInteraction(2.0)
    @test prepare_interaction(U, 1, τ, λ) === U
    @test hard_core_radius(U) == 0.0 && hard_core_radius(LiebLinigerInteraction(Inf)) == 0.0
    @test interaction_range(U) == Inf
    @test is_exact_propagator(U)
end

# Links at |x|, |x′| ≤ 1.5√σ, where the free propagator is not small, on both sides of contact.
@testset "pair action against the eigenstate sum, g = $g" for g in (0.3, 2.0, 20.0, 1.0e3, Inf)
    U = LiebLinigerInteraction(g)
    xs = collect(range(-1.5, 1.5; length = 13)) .* sqrt(σ)
    ρ = line_propagator(g, λ, σ, xs, xs; Λ = 20 * sqrt(σ))
    worst = maximum(
        abs(exp(pair_action(U, link(x, y)..., τ, λ)) - ρ[i, j] / free_line_propagator(σ, x, y))
            for (i, x) in enumerate(xs), (j, y) in enumerate(xs)
    )
    @test worst < 1.0e-12
end

@testset "repulsive: the pair action is never positive" begin
    for g in (0.1, 2.0, 1.0e6, Inf), x in range(-2, 2; length = 21), y in range(-2, 2; length = 21)
        @test pair_action(LiebLinigerInteraction(g), link(x, y)..., τ, λ) <= 0
    end
end

@testset "hard core: a crossing link has zero weight, a link on one side 1 - exp(-|x||x′|/σ)" begin
    U = LiebLinigerInteraction(Inf)
    @test pair_action(U, link(0.2, -0.1)..., τ, λ) == -Inf
    @test pair_action(U, link(-0.3, 0.0)..., τ, λ) == -Inf
    @test pair_action(U, link(0.2, 0.3)..., τ, λ) ≈ log1p(-exp(-0.06 / σ))
    @test pair_action(U, link(-0.2, -0.3)..., τ, λ) ≈ log1p(-exp(-0.06 / σ))
    # the finite coupling approaches it
    for (x, y) in ((0.2, 0.3), (0.05, 0.4), (0.2, -0.1))
        @test exp(pair_action(LiebLinigerInteraction(1.0e9), link(x, y)..., τ, λ)) ≈ exp(pair_action(U, link(x, y)..., τ, λ)) atol = 1.0e-8
    end
end

@testset "the τ-derivative is a central difference of the action, g = $g" for g in (0.3, 2.0, 50.0, 1.0e5, Inf)
    U = LiebLinigerInteraction(g)
    ϵ = 1.0e-6
    for (x, y) in ((0.1, 0.2), (0.1, -0.2), (0.5, 0.05), (-0.3, 0.4), (0.0, 0.3), (1.0, -1.0), (0.02, -0.01))
        isinf(g) && x * y <= 0 && continue
        args = link(x, y)
        fd = (pair_action(U, args..., τ + ϵ, λ) - pair_action(U, args..., τ - ϵ, λ)) / 2ϵ
        @test pair_action_derivative(U, args..., τ, λ) ≈ fd rtol = 1.0e-6 atol = 1.0e-8
    end
end

# The closed form ln(1 - E √π w erfcx(w + u)) of the link from x to x′ and its τ-derivative in
# 512-bit arithmetic, at couplings where 1 - E Q, the transmitted fraction of a crossing link,
# is of order 1/(κ√σ)². E = exp(-(|x||x′| + x x′)/(2σ)) is formed from the signed ends, as the
# package forms it from the squared lengths.
function closed_form(g, x, x′, τ, λ)
    return setprecision(BigFloat, 512) do
        X, X′, s = big(x), big(x′), abs(big(x)) + abs(big(x′))
        f(τ) = begin
            σ = 2λ * τ
            w = big(g) / (4λ) * sqrt(σ)
            log(1 - exp(-(abs(X) * abs(X′) + X * X′) / (2σ)) * sqrt(big(π)) * w * erfcx(w + s / (2sqrt(σ))))
        end
        ϵ = big(1.0e-30)
        Float64(f(big(τ))), Float64((f(big(τ) + ϵ) - f(big(τ) - ϵ)) / 2ϵ)
    end
end

@testset "conditioning at strong coupling, g = $g" for g in (1.0e2, 1.0e4, 1.0e8, 1.0e12)
    U = LiebLinigerInteraction(g)
    for (x, y) in ((0.3, -0.2), (0.01, -0.02), (1.5, -1.0), (0.2, 0.3), (0.0, -0.5))
        args = link(x, y)
        u, du = closed_form(g, x, y, τ, λ)
        @test pair_action(U, args..., τ, λ) ≈ u rtol = 1.0e-12
        @test pair_action_derivative(U, args..., τ, λ) ≈ du rtol = 1.0e-10
    end
end

@testset "a hard-core gas starts without crossing worldlines" begin
    for seed in 1:20
        s = System(NoPotential(), LiebLinigerInteraction(Inf); N = 6, M = 8, β = 0.5, L = 6.0, dim = 1, seed)
        r = positions(s)
        # the order of the particles around the ring is the same on every slice
        order(j) = circshift(sortperm(r[1, j, :]), 1 - argmin(sortperm(r[1, j, :])))
        @test all(j -> order(j) == order(1), 1:8)
    end
end
