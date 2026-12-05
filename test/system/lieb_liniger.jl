# The one-dimensional contact pair action against references that do not use its closed
# form: the eigenstate sum of the relative coordinate (test/helpers/lieb_liniger.jl), a
# central difference in τ for the derivative, and the closed form in 512-bit arithmetic where
# double precision cancels (docs/derivations.md §18).
using PIMC, Test
using PIMC: pair_action, pair_action_derivative, prepare_interaction, link_geometry, interaction_range, is_exact_propagator, is_pair_propagator
using SpecialFunctions: erfcx
using Random: Xoshiro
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
    @test interaction_range(U) == Inf
    @test is_exact_propagator(U) && is_pair_propagator(U)
    # a box below 8√σ is refused: at σ = 2λτ = 0.25, L = 4 is the smallest accepted
    for g in (2.0, Inf)
        @test_throws ArgumentError System(NoPotential(), LiebLinigerInteraction(g); N = 2, M = 4, β = 1.0, L = 2.0, λ, dim = 1)
        @test_throws ArgumentError System(NoPotential(), LiebLinigerInteraction(g); N = 2, M = 4, β = 1.0, L = 3.99, λ, dim = 1)
        @test System(NoPotential(), LiebLinigerInteraction(g); N = 2, M = 4, β = 1.0, L = 4.0, λ, dim = 1, seed = 1) isa System
    end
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

# Links whose relative coordinate passes the antipode of a ring of L = 4 between two slices
# (σ = 0.05), with particle B at rest: read as one link on one side of contact, they carry no
# correction (the touching probability exp(-|x||x′|/σ) is below e⁻⁴⁰), the same taken
# backwards; through the minimum image of the far end they would cross contact.
@testset "a link past the antipode is one link on one side of contact" begin
    L, τa = 4.0, 0.05
    o = [0.0]
    for (x, x′) in ((0.8, -1.4), (1.0, -1.1), (1.2, -1.3))
        far = x′ + L    # the end farther from contact, moved by one box length
        for U in (LiebLinigerInteraction(Inf), LiebLinigerInteraction(5.0))
            forward = link_geometry(U, [x], [x′], o, o, zeros(1), L)
            backward = link_geometry(U, [x′], [x], o, o, zeros(1), L)
            @test all(forward .≈ (x^2, far^2, (far - x)^2))
            @test all(backward .≈ (far^2, x^2, (far - x)^2))
            @test 0 >= pair_action(U, forward..., τa, λ) > -1.0e-15
            @test pair_action(U, forward..., τa, λ) == pair_action(U, backward..., τa, λ)
        end
        # a primitive pair potential sees the minimum image on each slice
        @test all(link_geometry(HarmonicInteraction(1.0), [x], [x′], o, o, zeros(1), L) .≈ (x^2, x′^2, (L - abs(x - x′))^2))
    end
    # a link within half the box is read as it is, without further rounding
    @test link_geometry(LiebLinigerInteraction(Inf), [0.3], [-0.5], o, o, zeros(1), L) === (0.3^2, 0.5^2, (-0.5 - 0.3)^2)
    @test pair_action(LiebLinigerInteraction(Inf), link_geometry(LiebLinigerInteraction(Inf), [0.3], [-0.5], o, o, zeros(1), L)..., τa, λ) == -Inf
end

# The relative link is the difference of the two particles' own links, D = Δa - Δb. On a ring
# of L = 1, A goes 0.1 → 0.4 and B goes 0 → -0.3: they move apart by 0.6 and never meet, while
# the minimum images of their separation on the two slices, 0.1 and -0.3, are on opposite
# sides of contact. Read as one link from 0.1 to 0.7 it has the weight 1 - exp(-0.07/σ);
# the same holds with the particles exchanged, the link reversed, or both, and when A crosses
# the edge of the box. Two particles that do cross keep their crossing link.
@testset "the relative link is the difference of the two links" begin
    L, τa = 1.0, 0.01
    σa = 2λ * τa
    U = LiebLinigerInteraction(Inf)
    one_link = (0.1^2, 0.7^2, 0.6^2)
    @test all(link_geometry(U, [0.1], [0.4], [0.0], [-0.3], zeros(1), L) .≈ one_link)
    @test all(link_geometry(U, [0.0], [-0.3], [0.1], [0.4], zeros(1), L) .≈ one_link)
    @test all(link_geometry(U, [0.4], [0.1], [-0.3], [0.0], zeros(1), L) .≈ (0.7^2, 0.1^2, 0.6^2))
    @test all(link_geometry(U, [-0.3], [0.0], [0.4], [0.1], zeros(1), L) .≈ (0.7^2, 0.1^2, 0.6^2))
    @test pair_action(U, link_geometry(U, [0.1], [0.4], [0.0], [-0.3], zeros(1), L)..., τa, λ) ≈ log1p(-exp(-0.07 / σa))
    # the same pair displaced by 0.45, so that A crosses the edge of the box
    shifted = link_geometry(U, [0.1 + 0.45], [0.4 + 0.45] .- L, [0.45], [-0.3 + 0.45], zeros(1), L)
    @test all(shifted .≈ one_link)
    # a pair that does cross between the slices: A 0.1 → -0.1, B 0 → 0
    @test pair_action(U, link_geometry(U, [0.1], [-0.1], [0.0], [0.0], zeros(1), L)..., τa, λ) == -Inf
    # a primitive pair potential keeps the minimum image on each slice
    @test all(link_geometry(HarmonicInteraction(1.0), [0.1], [0.4], [0.0], [-0.3], zeros(1), L) .≈ (0.1^2, 0.3^2, 0.4^2))
end

# In every dimension the reading of a pair propagator's link does not depend on which
# particle is first, and reversing the link exchanges its ends: random links in a square box
# of side 1 whose two particle links are up to half the box long, so that one in three (in
# one dimension) to seven in ten (in three) take the joint reading.
@testset "the link reading is symmetric under exchange and reversal, dim = $dim" for dim in (1, 2, 3)
    U = ContactInteraction(1.0; rmax = 0.4)
    rng = Xoshiro(7)
    point() = rand(rng, dim) .- 0.5
    exchanged, reversed, nearer = 0, 0, 0
    for _ in 1:10_000
        a, a′, b, b′ = point(), point(), point(), point()
        rr, rr′, dd = link_geometry(U, a, a′, b, b′, zeros(dim), 1.0)
        exchanged += all(link_geometry(U, b, b′, a, a′, zeros(dim), 1.0) .≈ (rr, rr′, dd))
        reversed += all(link_geometry(U, a′, a, b′, b, zeros(dim), 1.0) .≈ (rr′, rr, dd))
        nearer += min(rr, rr′) <= dim / 4 + 1.0e-12     # the nearer end keeps its minimum image
    end
    @test exchanged == reversed == nearer == 10_000
end

# Around z = w + u = 8, where `reflection_terms` changes from the closed form to the
# asymptotic series, and on both sides of it: a crossing link (x = -x′ = 0.1) at the coupling
# that puts z at each value, against the closed form in 512-bit arithmetic. The series is
# not accurate far below the onset, and the closed form cancels far above it.
@testset "action and derivative across the series onset, z = $z" for z in (0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 7.99, 8.01, 12.0, 30.0, 100.0)
    x, x′ = 0.1, -0.1
    u = (abs(x) + abs(x′)) / (2 * sqrt(σ))
    g = 4λ * (z - u) / sqrt(σ)
    U = LiebLinigerInteraction(g)
    v, dv = closed_form(g, x, x′, τ, λ)
    @test pair_action(U, link(x, x′)..., τ, λ) ≈ v rtol = 1.0e-12
    @test pair_action_derivative(U, link(x, x′)..., τ, λ) ≈ dv rtol = 1.0e-10
end

# The pair action summed over every pair link of the configuration, through the public API.
function total_pair_action(s, U, L, λ)
    r, next, N, M = positions(s), permutation(s), nparticles(s), nslices(s)
    successor(p, j) = j < M ? (p, j + 1) : (next[p], 1)
    total = 0.0
    for j in 1:M, p in 1:(N - 1), q in (p + 1):N
        (p′, j′), (q′, _) = successor(p, j), successor(q, j)
        geometry = link_geometry(U, r[:, j, p], r[:, j′, p′], r[:, j, q], r[:, j′, q′], zeros(1), L)
        total += pair_action(U, geometry..., timestep(s), λ)
    end
    return total
end

# A degenerate hard-core gas, where free closed paths of neighbours cross with certainty,
# starts from ordered straight worldlines and is a valid configuration of positive weight.
@testset "a dense hard-core gas constructs, N = $N, L = $L, β = $β, M = $M" for (N, L, β, M) in
    ((16, 6.0, 1.0, 16), (24, 6.0, 1.0, 16), (16, 8.0, 4.0, 40), (32, 16.0, 1.0, 20))
    U = LiebLinigerInteraction(Inf)
    s = System(NoPotential(), U; N, M, β, L, λ, dim = 1, seed = 1)
    @test PIMC.check_invariants(s)
    @test isfinite(total_pair_action(s, U, L, λ))
    moves = canonical_moves(s)
    thermalise!(s, moves; steps = 200)
    @test PIMC.check_invariants(s)
    @test isfinite(total_pair_action(s, U, L, λ))
end

# A user interaction with a finite core that also forbids crossing in one dimension: ten rods
# of length 0.5 do not fit on a ring of 4, so no start has positive weight, the ordered one
# included, and the constructor says so.
struct HardRod <: PIMC.AbstractInteraction
    a::Float64
end
PIMC.pair_action(U::HardRod, rr, rr′, dd, τ, λ) = rr < U.a^2 || rr′ < U.a^2 ? -Inf : 0.0
PIMC.pair_action_derivative(::HardRod, rr, rr′, dd, τ, λ) = 0.0

@testset "a start of zero weight throws" begin
    @test_throws ArgumentError System(NoPotential(), HardRod(0.5); N = 10, M = 8, β = 1.0, L = 4.0, λ, dim = 1, seed = 1)
end
