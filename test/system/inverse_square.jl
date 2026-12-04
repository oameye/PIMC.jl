# The inverse-square pair action against references that do not use its partial-wave sum:
# e⁻ᶻ I_ν(z) against its power series in 512-bit arithmetic, the partial waves of the pair
# action projected out by quadrature against the exact spectrum t^{2n + ν + 1} of the trapped
# relative chain (test/helpers/inverse_square.jl), the free limit, the one-dimensional hard
# core, and a central difference in τ for the derivative (docs/derivations.md §19).
using PIMC, Test
using PIMC: pair_action, pair_action_derivative, prepare_interaction, interaction_range, is_exact_propagator, is_pair_propagator, scaled_besseli
using SpecialFunctions: gamma
using LinearAlgebra: Symmetric, SymTridiagonal, eigen, eigvals
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "inverse_square.jl"))

const λ = 0.5

@testset "construction" begin
    for g in (0.0, -1.0, NaN, Inf)
        @test_throws ArgumentError InverseSquareInteraction(g)
    end
    U = InverseSquareInteraction(1.0)
    @test is_exact_propagator(U) && is_pair_propagator(U)
    for dim in 1:3
        P = prepare_interaction(U, dim, 0.1, λ)
        @test P isa PIMC.InverseSquarePropagator
        @test prepare_interaction(P, dim, 0.2, λ) === P
        @test_throws ArgumentError prepare_interaction(P, dim == 3 ? 1 : dim + 1, 0.1, λ)
        @test interaction_range(P) == Inf
        @test is_exact_propagator(P) && is_pair_propagator(P)
    end
    @test_throws ArgumentError prepare_interaction(U, 4, 0.1, λ)
    @test_throws ArgumentError System(NoPotential(), U; N = 2, M = 4, β = 1.0, L = 4.0, dim = 4)
    # a box below 8√σ is refused: at σ = 2λτ = 0.25, L = 4 is the smallest accepted
    @test_throws ArgumentError System(NoPotential(), U; N = 2, M = 4, β = 1.0, L = 3.99, λ, dim = 2)
    @test System(NoPotential(), U; N = 2, M = 4, β = 1.0, L = 4.0, λ, dim = 2, seed = 1) isa System
end

# The power series Σₖ (z/2)^{ν+2k}/(k! Γ(ν + k + 1)) e⁻ᶻ, all terms positive, in 512-bit arithmetic.
function series_besseli(ν, z)
    return setprecision(BigFloat, 512) do
        ν, z = BigFloat(ν), BigFloat(z)
        term = (z / 2)^ν / gamma(ν + 1)
        total, k = term, 0
        while term > total * big(10)^-40
            k += 1
            term *= (z / 2)^2 / (k * (ν + k))
            total += term
        end
        Float64(total * exp(-z))
    end
end

# Orders and arguments on both sides of the region boundaries ν = 15 and z = 40.
@testset "e⁻ᶻ I_ν(z) against its power series" begin
    νs = (0.0, 0.01, 0.3, 0.5, 1.0, 1.7, 3.5, 7.2, 12.0, 14.99, 15.0, 15.5, 19.0, 23.0, 35.0, 60.0)
    zs = (1.0e-4, 0.01, 0.1, 0.5, 1.0, 3.0, 7.0, 15.0, 25.0, 39.9, 40.1, 45.0, 60.0, 100.0, 300.0, 1000.0)
    relative, scale = 0.0, 0.0
    for ν in νs, z in zs
        exact = series_besseli(ν, z)
        value = scaled_besseli(ν, z)
        # below the smallest normal number both may round to zero
        exact > floatmin() && (relative = max(relative, abs(value / exact - 1)))
        scale = max(scale, abs(value - exact) * sqrt(2π * z))
    end
    @test relative < 5.0e-14
    @test scale < 2.0e-15
end

# Gauss-Legendre nodes and weights on [a, b] (Golub-Welsch).
function gauss_legendre(n, a, b)
    E = eigen(SymTridiagonal(zeros(n), [k / sqrt(4k^2 - 1) for k in 1:(n - 1)]))
    return (a + b) / 2 .+ (b - a) / 2 .* E.values, (b - a) .* E.vectors[1, :] .^ 2
end

function legendre(ℓ, c)
    p, p′ = 1.0, 0.0
    for n in 0:(ℓ - 1)
        p, p′ = ((2n + 1) * c * p - n * p′) / (n + 1), p
    end
    return p
end

"""
The leading eigenvalues of the partial waves `ℓs` of the relative transfer kernel
e^{-τr²/8} ρ₀ exp(pair_action) e^{-τr′²/8} at λ = 1/2 in `d` dimensions, projected out by
Gauss-Legendre quadrature over the angle (`nc` nodes) and the radius on [0, R] (`nr` nodes);
in one dimension the kernel on the half-line x, x′ > 0. The kernel is symmetric in r and r′,
and every wave projects the same values of the pair action, so each is evaluated once.
"""
function channel_eigenvalues(d, g, τ, ℓs; nr = 100, R = 12.0, nc = 48)
    U = prepare_interaction(InverseSquareInteraction(g), d, τ, λ)
    σ = 2λ * τ
    rs, wr = gauss_legendre(nr, 0.0, R)
    θs, wθ = d == 1 ? ([0.0], [1.0]) : gauss_legendre(nc, 0.0, π)
    ρ(rr, rr′, dd) = exp(-dd / (4σ) + pair_action(U, rr, rr′, dd, τ, λ)) / (4π * σ)^(d / 2)
    # ∫ dΩ over the angle between r and r′: 2∫₀^π dθ cos(ℓθ) in two dimensions,
    # 2π ∫₀^π dθ sin θ P_ℓ(cos θ) in three
    angular(ℓ, θ, w) = d == 1 ? 1.0 : d == 2 ? 2w * cos(ℓ * θ) : 2π * w * sin(θ) * legendre(ℓ, cos(θ))
    Ks = [zeros(nr, nr) for _ in ℓs]
    for i in 1:nr, j in i:nr
        r, r′ = rs[i], rs[j]
        scale = exp(-τ * (r^2 + r′^2) / 8) * (r * r′)^((d - 1) / 2) * sqrt(wr[i] * wr[j])
        for (θ, w) in zip(θs, wθ)
            dd = d == 1 ? (r - r′)^2 : r^2 + r′^2 - 2r * r′ * cos(θ)
            # links longer than √(200σ) weigh below e⁻⁵⁰ of the free peak and are left out: the
            # entries they leave out are below 10⁻¹⁸, which moves no eigenvalue by more than
            # nr times that, 10⁻¹⁶ of itself, against the tolerance of 10⁻¹⁰
            dd < 200σ || continue
            value = scale * ρ(r^2, r′^2, dd)
            for (K, ℓ) in zip(Ks, ℓs)
                K[i, j] += angular(ℓ, θ, w) * value
            end
        end
        for K in Ks
            K[j, i] = K[i, j]
        end
    end
    return [sort(eigvals(Symmetric(K)); rev = true) for K in Ks]
end

# The exact eigenvalues t^{2n + νℓ + 1}, cosh η = 1 + τ²/2, test both the partial-wave orders
# and the sum over them: a wrong order or a missing wave moves every eigenvalue of its channel.
@testset "partial waves $ℓs in $d dimensions against the spectrum of the trapped chain, g = $g" for (d, ℓs, g, τ) in
    ((1, (0,), 1.3, 0.2), (1, (0,), 20.0, 0.1), (2, (0, 1, 2), 1.3, 0.2), (2, (0,), 10.0, 0.05), (3, (0, 1, 2), 1.3, 0.2), (3, (1,), 0.05, 0.1))
    t = exp(-acosh(1 + τ^2 / 2))
    for (ℓ, eigenvalues) in zip(ℓs, channel_eigenvalues(d, g, τ, ℓs))
        ν = sqrt((ℓ + (d - 2) / 2)^2 + g)   # γ = g/(2λ) = g
        @test eigenvalues[1:3] ≈ [t^(2n + ν + 1) for n in 0:2] rtol = 1.0e-10
    end
end

@testset "repulsive: the pair action is never positive, and -Inf at contact" begin
    τ = 0.1
    for d in 1:3, g in (0.01, 1.0, 100.0)
        U = prepare_interaction(InverseSquareInteraction(g), d, τ, λ)
        @test pair_action(U, 0.0, 0.0, 0.0, τ, λ) == -Inf
        @test pair_action(U, 0.0, 0.3, 0.3, τ, λ) == -Inf
        for r in (0.01, 0.2, 1.0, 3.0), r′ in (0.05, 0.3, 2.5), c in (-1.0, -0.4, 0.3, 1.0)
            d == 1 && abs(c) < 1 && continue
            @test pair_action(U, r^2, r′^2, r^2 + r′^2 - 2r * r′ * c, τ, λ) <= 0
        end
    end
end

@testset "one dimension: worldlines cannot cross, and g → 0 is the hard core" begin
    τ, σ = 0.1, 2λ * 0.1
    U = prepare_interaction(InverseSquareInteraction(2.0), 1, τ, λ)
    link(x, x′) = (x^2, x′^2, (x - x′)^2)
    @test pair_action(U, link(0.2, -0.1)..., τ, λ) == -Inf
    @test pair_action(U, link(-0.3, 0.4)..., τ, λ) == -Inf
    @test pair_action(U, link(0.2, 0.3)..., τ, λ) == pair_action(U, link(-0.2, -0.3)..., τ, λ)
    # ν = √(1/4 + γ) → 1/2, the odd free wave: ρ/ρ₀ = 1 - exp(-|x||x′|/σ), to first order in γ
    weak = prepare_interaction(InverseSquareInteraction(1.0e-10), 1, τ, λ)
    for (x, y) in ((0.2, 0.3), (0.05, 0.4), (1.0, 1.2), (3.0, 2.5))
        @test exp(pair_action(weak, link(x, y)..., τ, λ)) ≈ -expm1(-x * y / σ) atol = 1.0e-8
    end
    # two particles in a dense line start ordered and in reach of each other, at finite action
    s = System(NoPotential(), InverseSquareInteraction(2.0); N = 6, M = 8, β = 1.0, L = 4.0, λ, dim = 1, seed = 3)
    @test issorted(positions(s)[1, 1, :])
end

# The free sum of three dimensions (νℓ = ℓ + 1/2 to rounding at γ = 10⁻²⁰) on links in every
# direction, up to z = 125, where the sum alternates for c < 0 and its terms reach e^{z(1 - c)}
# of the result: the propagator stays within 10⁻¹⁴ of the free peak, ρ/ρ₀ within 10⁻¹⁴ of 1
# times exp(dd/(4σ)) (docs/derivations.md §19). At γ > 0 the limit is not uniform near
# contact, where ρ/ρ₀ - 1 ≈ γ ln z.
@testset "three dimensions, γ → 0: the free propagator on every link" begin
    τ, σ = 0.1, 2λ * 0.1
    U = prepare_interaction(InverseSquareInteraction(1.0e-20), 3, τ, λ)
    worst = 0.0
    for r in (0.05, 0.3, 1.0, 2.0, 5.0), r′ in (0.1, 0.5, 1.5, 5.0), c in range(-1, 1; length = 21)
        dd = r^2 + r′^2 - 2r * r′ * c
        F = exp(pair_action(U, r^2, r′^2, dd, τ, λ))
        worst = max(worst, abs(F - 1) * exp(-dd / (4σ)))
    end
    @test worst < 1.0e-14
end

@testset "the τ-derivative is a central difference of the action, d = $d" for d in 1:3
    # ϵ balances the rounding of the action, amplified e^{z(1 - c)} ≈ e⁹ times on the backward
    # link, against the truncation of the difference
    τ, ϵ = 0.1, 1.0e-5
    U = prepare_interaction(InverseSquareInteraction(1.5), d, τ, λ)
    for (r, r′, c) in ((0.1, 0.2, 1.0), (0.5, 0.05, 1.0), (0.4, 0.4, -0.5), (1.0, 1.3, 0.2), (2.0, 2.1, 0.9), (1.0, 0.9, -1.0), (0.02, 0.03, 0.0))
        d == 1 && c < 1 && continue   # a crossing link has zero weight in one dimension
        args = (r^2, r′^2, r^2 + r′^2 - 2r * r′ * c)
        fd = (pair_action(U, args..., τ + ϵ, λ) - pair_action(U, args..., τ - ϵ, λ)) / 2ϵ
        @test pair_action_derivative(U, args..., τ, λ) ≈ fd rtol = 1.0e-6 atol = 1.0e-8
    end
end
