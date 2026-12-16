# The inverse-square pair action against references that do not use its partial-wave sum:
# e⁻ᶻ I_ν(z) against its power series in 512-bit arithmetic, the partial waves of the pair
# action projected out by quadrature against the exact spectrum t^{2n + ν + 1} of the trapped
# relative chain (test/helpers/inverse_square.jl), the partial-wave sum in 512-bit
# arithmetic, the closed form of the Calogero pair at α = 2, the one-dimensional hard core,
# and a central difference in τ for the derivative (docs/derivations.md §19).
using PathIntegralMonteCarlo, Test
using PathIntegralMonteCarlo: pair_action, pair_action_derivative, prepare_interaction, interaction_range, is_exact_propagator, scaled_besseli, scaled_besseli_slope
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
    for dim in 1:3
        P = prepare_interaction(U, dim, 0.1, λ)
        @test P isa PathIntegralMonteCarlo.InverseSquarePropagator
        @test prepare_interaction(P, dim, 0.2, λ) === P
        @test_throws ArgumentError prepare_interaction(P, dim == 3 ? 1 : dim + 1, 0.1, λ)
        @test interaction_range(P) == Inf
        @test is_exact_propagator(P)
    end
    @test_throws ArgumentError prepare_interaction(U, 4, 0.1, λ)
    # γ = g/(2λ) must be finite: its orders would make the partial waves NaN
    @test_throws ArgumentError prepare_interaction(InverseSquareInteraction(1.0e308), 3, 0.1, 0.25)
    @test_throws ArgumentError prepare_interaction(prepare_interaction(InverseSquareInteraction(1.0e308), 3, 0.1, 0.5), 3, 0.1, 0.25)
    @test_throws ArgumentError System(NoPotential(), U; N = 2, M = 4, β = 1.0, L = 4.0, dim = 4)
    # a box below 8√σ is refused: at σ = 2λτ = 0.25, L = 4 is the smallest accepted
    @test_throws ArgumentError System(NoPotential(), U; N = 2, M = 4, β = 1.0, L = 3.99, λ, dim = 2)
    @test System(NoPotential(), U; N = 2, M = 4, β = 1.0, L = 4.0, λ, dim = 2, seed = 1) isa System
end

# Arithmetic of the references, 512 bits.
const PRECISION = 512

# The power series Σₖ (z/2)^{ν+2k}/(k! Γ(ν + k + 1)) e⁻ᶻ, all terms positive, to 10⁻⁴⁰ of the
# sum; called within `setprecision(BigFloat, PRECISION)`.
function big_scaled_besseli(ν, z)
    ν, z = BigFloat(ν), BigFloat(z)
    term = (z / 2)^ν / gamma(ν + 1)
    total, k = term, 0
    while term > total * big(10)^-40
        k += 1
        term *= (z / 2)^2 / (k * (ν + k))
        total += term
    end
    return total * exp(-z)
end

series_besseli(ν, z) = setprecision(() -> Float64(big_scaled_besseli(ν, z)), BigFloat, PRECISION)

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

# The slope (1/2 + ν - z) Ĩ_ν + z Ĩ_{ν+1} of the free radial propagator, on both sides of the
# region boundaries and up to z = 10⁴, where the recurrence form would lose a factor of z.
@testset "slope of √z e⁻ᶻ I_ν(z) against its power series" begin
    νs = (0.0, 0.3, 0.5, 1.0, 3.5, 7.2, 14.0, 14.5, 14.99, 15.0, 15.5, 23.0, 35.5, 60.0)
    zs = (1.0e-4, 0.01, 0.5, 3.0, 15.0, 39.9, 40.1, 100.0, 1000.0, 1.0e4)
    scale = 0.0
    for ν in νs, z in zs
        exact = setprecision(BigFloat, PRECISION) do
            Float64((0.5 + big(ν) - z) * big_scaled_besseli(ν, z) + z * big_scaled_besseli(ν + 1, z))
        end
        I, slope = scaled_besseli_slope(ν, z)
        @test I === scaled_besseli(ν, z)
        scale = max(scale, abs(slope - exact) * sqrt(2π * z))
    end
    @test scale < 1.0e-14
end

# The power series below z = 10⁻⁴ down to the smallest subnormal z, where Miller's recurrence
# would overflow near 10⁻⁶⁰, and Debye's expansion up to ν = 1000, where the relative error
# grows with the magnitude of its exponent as the value approaches underflow (`scaled_besseli`).
@testset "e⁻ᶻ I_ν(z) at small arguments and large orders" begin
    νs = (0.0, 0.01, 0.5, 1.0, 3.5, 7.2, 14.99, 15.0, 15.5, 60.0, 144.5, 300.0, 1000.0)
    zs = (5.0e-324, 1.0e-300, 1.0e-120, 1.0e-60, 1.0e-20, 1.0e-12, 1.0e-8, 9.99e-5, 0.94, 30.0, 1000.0)
    relative, shallow, low_orders, scale = 0.0, 0.0, 0.0, 0.0
    for ν in νs, z in zs
        exact = series_besseli(ν, z)
        value = scaled_besseli(ν, z)
        @test isfinite(value) && value >= 0
        if exact > floatmin()
            error = abs(value / exact - 1)
            relative = max(relative, error)
            exact * sqrt(2π * z) >= exp(-50) && (shallow = max(shallow, error))
            ν < 15 && (low_orders = max(low_orders, error))
        end
        scale = max(scale, abs(value - exact) * sqrt(2π * z))
    end
    @test relative < 2.5e-13
    @test shallow < 4.0e-14
    @test low_orders < 1.0e-14
    @test scale < 5.0e-15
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

# A stronger repulsion weighs every path less (Feynman-Kac), so the ratio falls strictly as g
# grows, from below 1 at the weakest. Checked on links where its evaluation error,
# 10⁻¹⁵ e^{z(1 - c)} (docs/derivations.md §19), is below 10⁻⁶: on longer backward links the
# evaluated ratio carries no information beyond its bounds 0 and 1.
@testset "repulsive: the pair action is negative, falls as g grows, and is -Inf at contact" begin
    τ, σ = 0.1, 2λ * 0.1
    for d in 1:3
        Us = [prepare_interaction(InverseSquareInteraction(g), d, τ, λ) for g in (0.01, 1.0, 100.0)]
        for U in Us
            @test pair_action(U, 0.0, 0.0, 0.0, τ, λ) == -Inf
            @test pair_action(U, 0.0, 0.3, 0.3, τ, λ) == -Inf
        end
        for r in (0.01, 0.2, 1.0, 3.0), r′ in (0.05, 0.3, 2.5), c in (-1.0, -0.4, 0.3, 1.0)
            d == 1 && c < 1 && continue   # a crossing link has zero weight in one dimension
            dd = r^2 + r′^2 - 2r * r′ * c
            (dd - (r - r′)^2) / (4σ) < 20 || continue
            u = [pair_action(U, r^2, r′^2, dd, τ, λ) for U in Us]
            @test 0 > u[1] > u[2] > u[3]
        end
    end
end

@testset "one dimension: worldlines cannot cross, α = 2 in closed form, and g → 0 is the hard core" begin
    τ, σ = 0.1, 2λ * 0.1
    U = prepare_interaction(InverseSquareInteraction(2.0), 1, τ, λ)
    link(x, x′) = (x^2, x′^2, (x - x′)^2)
    @test pair_action(U, link(0.2, -0.1)..., τ, λ) == -Inf
    @test pair_action(U, link(-0.3, 0.4)..., τ, λ) == -Inf
    # g = 2λ α(α - 1) = 2 is α = 2, ν = 3/2, where √(2πz) e⁻ᶻ I_{3/2}(z) = 1 + e⁻²ᶻ - (1 - e⁻²ᶻ)/z,
    # evaluated in 512-bit arithmetic against its cancellation at small z
    calogero(z) = setprecision(() -> Float64(1 + exp(-2big(z)) + expm1(-2big(z)) / big(z)), BigFloat, PRECISION)
    for (x, x′) in ((0.2, 0.3), (-0.05, -0.4), (1.0, 1.2), (-3.0, -2.5), (0.01, 0.02))
        @test exp(pair_action(U, link(x, x′)..., τ, λ)) ≈ calogero(x * x′ / (2σ)) rtol = 1.0e-13
    end
    # ν = √(1/4 + γ) → 1/2, the odd free wave: ρ/ρ₀ = 1 - exp(-|x||x′|/σ), to first order in γ
    weak = prepare_interaction(InverseSquareInteraction(1.0e-10), 1, τ, λ)
    for (x, y) in ((0.2, 0.3), (0.05, 0.4), (1.0, 1.2), (3.0, 2.5))
        @test exp(pair_action(weak, link(x, y)..., τ, λ)) ≈ -expm1(-x * y / σ) atol = 1.0e-8
    end
    # two particles in a dense line start ordered and in reach of each other, at finite action
    s = System(NoPotential(), InverseSquareInteraction(2.0); N = 6, M = 8, β = 1.0, L = 4.0, λ, dim = 1, seed = 3)
    @test issorted(positions(s)[1, 1, :])
end

# The partial waves wℓ Ĩ_νℓ(z) of `InverseSquareInteraction` at λ = 1/2 as 512-bit numbers,
# until they fall below 10⁻⁴⁰ of their sum past ℓ + μ = √z, and the ratio they sum to on a link
# with c = r̂·r̂′. Its error, about 10⁻⁴⁰ e^{z(1 - c)}, is brought to 10⁻⁴⁰ by the free weight
# e^{-dd/(4σ)} ≤ e^{-z(1 - c)} that every comparison applies.
function reference_waves(d, g, z)
    return setprecision(BigFloat, PRECISION) do
        μ = big(d - 2) / 2
        waves, magnitude, ℓ = BigFloat[], big(0.0), 0
        while true
            w = d == 2 ? (ℓ == 0 ? 1 : 2) : 2ℓ + 1
            push!(waves, w * big_scaled_besseli(sqrt((ℓ + μ)^2 + big(g)), z))   # γ = g/(2λ) = g
            magnitude += waves[end]
            ℓ + μ > sqrt(big(z)) && waves[end] < magnitude * big(10)^-40 && return waves
            ℓ += 1
        end
    end
end

function reference_ratio(d, waves, z, c)
    return setprecision(BigFloat, PRECISION) do
        z, c = big(z), big(c)
        S, Q, Qprev = big(0.0), big(1.0), big(0.0)
        for (ℓ, wave) in zip(0:(length(waves) - 1), waves)
            S += Q * wave
            Q, Qprev = (d == 2 ? (ℓ == 0 ? c : 2c * Q - Qprev) : ((2ℓ + 1) * c * Q - ℓ * Qprev) / (ℓ + 1)), Q
        end
        (d == 2 ? 1 : sqrt(big(π) / (2z))) * exp(z * (1 - c)) * S
    end
end

# The partial-wave sum on links in every direction up to z = 125, where for c < 0 it
# alternates and its terms reach e^{z(1 - c)} of the result: the propagator stays within 10⁻¹⁴
# of the free peak, ρ/ρ₀ within 10⁻¹⁴ e^{dd/(4σ)} of the reference (docs/derivations.md §19).
# At γ = 1 the reference is at most 0.996 wherever that bound is below 1, so the clamp of the
# ratio to 1 hides no excess of the sum beyond the bound unless the bound exceeds 0.004.
@testset "the partial-wave sum in $d dimensions against 512-bit arithmetic" for d in 2:3
    τ, σ, g = 0.1, 2λ * 0.1, 1.0
    U = prepare_interaction(InverseSquareInteraction(g), d, τ, λ)
    worst = 0.0
    for r in (0.05, 0.3, 1.0, 2.0, 5.0), r′ in (0.1, 0.5, 1.5, 5.0)
        z = r * r′ / (2σ)
        waves = reference_waves(d, g, z)
        for c in range(-1, 1; length = 21)
            dd = r^2 + r′^2 - 2r * r′ * c
            F = exp(pair_action(U, r^2, r′^2, dd, τ, λ))
            worst = max(worst, abs(F - Float64(reference_ratio(d, waves, z, c))) * exp(-dd / (4σ)))
        end
    end
    @test worst < 1.0e-14
end

# At γ = 10⁴ and z = 0.05 the s-wave Ĩ_ν₀(z) is subnormal, 6·10⁻³¹⁹, and so is the sum of the
# bounds, of which 10⁻¹⁷ rounds to zero: the sum ends where the waves underflow, at the action
# of the reference to the precision of a subnormal ratio. At z = 5·10⁻⁶ every wave underflows
# and the link has zero weight. A dense gas at this coupling is placed.
@testset "strong coupling near contact in $d dimensions" for d in 2:3
    τ, σ, g = 0.1, 2λ * 0.1, 1.0e4
    U = prepare_interaction(InverseSquareInteraction(g), d, τ, λ)
    u = pair_action(U, 0.01, 0.01, 0.0, τ, λ)
    z = 0.01 / (2σ)   # |r| = |r′| = 0.1, c = 1
    @test u ≈ Float64(log(reference_ratio(d, reference_waves(d, g, z), z, 1.0))) atol = 1.0e-4
    @test pair_action(U, 1.0e-6, 1.0e-6, 0.0, τ, λ) == -Inf
    @test pair_action_derivative(U, 1.0e-6, 1.0e-6, 0.0, τ, λ) == 0
    s = System(HarmonicTrap(1.0), InverseSquareInteraction(2.0e4); N = 32, M = 8, β = 1.0, L = 12.0, λ, dim = d, seed = 1)
    @test nparticles(s) == 32
end

@testset "the τ-derivative is a central difference of the action, d = $d" for d in 1:3
    # ϵ balances the rounding of the action, amplified e^{z(1 - c)} ≈ e⁹ times on the backward
    # link, against the truncation of the difference
    τ, ϵ = 0.1, 1.0e-5
    U = prepare_interaction(InverseSquareInteraction(1.5), d, τ, λ)
    for (r, r′, c) in ((0.1, 0.2, 1.0), (0.5, 0.05, 1.0), (0.4, 0.4, -0.5), (1.0, 1.3, 0.2), (2.0, 2.1, 0.9), (1.0, 0.9, -1.0), (0.02, 0.03, 0.0), (5.0, 5.0, 1.0))
        d == 1 && c < 1 && continue   # a crossing link has zero weight in one dimension
        args = (r^2, r′^2, r^2 + r′^2 - 2r * r′ * c)
        fd = (pair_action(U, args..., τ + ϵ, λ) - pair_action(U, args..., τ - ϵ, λ)) / 2ϵ
        @test pair_action_derivative(U, args..., τ, λ) ≈ fd rtol = 1.0e-6 atol = 1.0e-8
    end
end
