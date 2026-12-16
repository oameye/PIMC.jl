# The pair action of one-dimensional hard rods against references that do not use its closed
# form: the eigenstate sum of the relative coordinate with a hard wall, shifted to the face
# of the core (test/helpers/lieb_liniger.jl), the strong-coupling contact interaction for
# rods of length 0, and a central difference in τ for the derivative (docs/derivations.md §18).
using PathIntegralMonteCarlo, Test
using PathIntegralMonteCarlo: pair_action, pair_action_derivative, prepare_interaction, link_geometry, interaction_range, is_exact_propagator
include(joinpath(@__DIR__, "..", "helpers", "lieb_liniger.jl"))

const λ, τ = 0.5, 0.1
const σ = 2λ * τ
link(x, x′) = (x^2, x′^2, (x - x′)^2)

@testset "construction" begin
    @test_throws ArgumentError HardRodInteraction(-0.1)
    @test_throws ArgumentError HardRodInteraction(NaN)
    @test_throws ArgumentError HardRodInteraction(Inf)
    @test HardRodInteraction(0) isa HardRodInteraction
    U = HardRodInteraction(0.5)
    @test_throws ArgumentError prepare_interaction(U, 2, τ, λ)
    @test_throws ArgumentError System(NoPotential(), U; N = 2, M = 10, β = 1.0, L = 8.0)
    @test prepare_interaction(U, 1, τ, λ) === U
    @test interaction_range(U) == Inf
    @test is_exact_propagator(U)
end

# At σ = 2λτ = 0.25 the pair propagator needs 8√σ = 4 of free length L - 2a beside the core.
@testset "the free length beside the core is at least 8√σ, a = $a" for a in (0.0, 0.5, 1.5)
    U = HardRodInteraction(a)
    @test_throws ArgumentError System(NoPotential(), U; N = 2, M = 4, β = 1.0, L = 3.99 + 2a, λ, dim = 1)
    @test System(NoPotential(), U; N = 2, M = 4, β = 1.0, L = 4.0 + 2a, λ, dim = 1, seed = 1) isa System
end

# Ten rods of length 0.5 fill a ring of 5, and the ordered start at spacing L/N touches every
# core; nine fit. A start compressed into a smaller extent does not fit either. The error
# names the rod length and the extent of the start.
@testset "the rods must fit in the box" begin
    U = HardRodInteraction(0.5)
    @test_throws ArgumentError System(NoPotential(), U; N = 10, M = 8, β = 1.0, L = 5.0, λ, dim = 1, seed = 1)
    message = try
        System(NoPotential(), U; N = 10, M = 8, β = 1.0, L = 5.0, λ, dim = 1, seed = 1)
        ""
    catch e
        e.msg
    end
    @test occursin("rods of length 0.5", message) && occursin("initial_extent = 2.5", message)
    @test_throws ArgumentError System(NoPotential(), U; N = 11, M = 8, β = 1.0, L = 5.0, λ, dim = 1, seed = 1)
    @test System(NoPotential(), U; N = 9, M = 8, β = 1.0, L = 5.0, λ, dim = 1, seed = 1) isa System
    @test_throws ArgumentError System(NoPotential(), U; N = 9, M = 8, β = 1.0, L = 5.0, λ, dim = 1, seed = 1, initial_extent = 2.0)
end

# Links with both ends within 1.5√σ of the faces of the core, on both sides of it and inside
# it. Outside the core the propagator is that of a hard point in the distance to the face,
# ρ(|x| - a, |x′| - a), from the eigenstates with a wall; a link with an end inside the core
# or one that crosses it has zero weight.
@testset "pair action against the eigenstate sum, a = $a" for a in (0.0, 0.3, 1.0)
    U = HardRodInteraction(a)
    gaps = collect(range(0, 1.5; length = 7)) .* sqrt(σ)
    ρ = line_propagator(Inf, λ, σ, gaps, gaps; Λ = 20 * sqrt(σ))
    worst = 0.0
    for (i, u) in enumerate(gaps), (j, v) in enumerate(gaps), side in (1, -1)
        x, y = side * (a + u), side * (a + v)
        expected = ρ[i, j] / free_line_propagator(σ, x, y)
        worst = max(worst, abs(exp(pair_action(U, link(x, y)..., τ, λ)) - expected))
        # the other side of contact, and inside the core
        @test pair_action(U, link(x, -y)..., τ, λ) == -Inf
        @test pair_action(U, link(side * a * (1 - u / 2), y)..., τ, λ) == -Inf
    end
    @test worst < 1.0e-12
end

@testset "closed form on one side, 1 - exp(-(|x| - a)(|x′| - a)/σ)" begin
    @test pair_action(HardRodInteraction(0), link(0.2, 0.3)..., τ, λ) ≈ log1p(-exp(-0.06 / σ))
    @test pair_action(HardRodInteraction(0.1), link(-0.2, -0.3)..., τ, λ) ≈ log1p(-exp(-0.02 / σ))
    @test pair_action(HardRodInteraction(0.1), link(0.1, 0.3)..., τ, λ) == -Inf
    @test pair_action(HardRodInteraction(0), link(-0.3, 0.0)..., τ, λ) == -Inf
    for a in (0.0, 0.2), x in range(-2, 2; length = 21), y in range(-2, 2; length = 21)
        @test pair_action(HardRodInteraction(a), link(x, y)..., τ, λ) <= 0
    end
end

# The strong-coupling contact interaction approaches rods of length 0.
@testset "rods of length 0 are the g → ∞ limit of the contact interaction" begin
    for (x, y) in ((0.2, 0.3), (0.05, 0.4), (0.2, -0.1))
        @test exp(pair_action(LiebLinigerInteraction(1.0e9), link(x, y)..., τ, λ)) ≈
            exp(pair_action(HardRodInteraction(0), link(x, y)..., τ, λ)) atol = 1.0e-8
    end
end

@testset "the τ-derivative is a central difference of the action, a = $a" for a in (0.0, 0.3)
    U = HardRodInteraction(a)
    ϵ = 1.0e-6
    for (x, y) in ((0.4, 0.5), (0.35, 0.9), (-0.6, -0.31), (1.3, 1.0), (0.32, 0.33))
        args = link(x, y)
        fd = (pair_action(U, args..., τ + ϵ, λ) - pair_action(U, args..., τ - ϵ, λ)) / 2ϵ
        @test pair_action_derivative(U, args..., τ, λ) ≈ fd rtol = 1.0e-6 atol = 1.0e-8
    end
    # a link of zero weight is never sampled
    @test pair_action_derivative(U, link(0.4, -0.4)..., τ, λ) == 0
end

# The pair action summed over every pair link of the configuration, and the smallest
# separation of two beads on one slice, through the public API.
function pair_sums(s, U, L, λ)
    r, next, N, M = positions(s), permutation(s), nparticles(s), nslices(s)
    successor(p, j) = j < M ? (p, j + 1) : (next[p], 1)
    total, closest = 0.0, Inf
    for j in 1:M, p in 1:(N - 1), q in (p + 1):N
        (p′, j′), (q′, _) = successor(p, j), successor(q, j)
        geometry = link_geometry(U, r[:, j, p], r[:, j′, p′], r[:, j, q], r[:, j′, q′], zeros(1), L)
        total += pair_action(U, geometry..., timestep(s), λ)
        closest = min(closest, sqrt(first(geometry)))
    end
    return total, closest
end

# The order of the particles around the ring is the same on every slice.
function ordered(s)
    r = positions(s)
    order(j) = (p = sortperm(r[1, j, :]); circshift(p, 1 - argmin(p)))
    return all(j -> order(j) == order(1), 1:nslices(s))
end

# A degenerate gas, where free closed paths of neighbours cross with certainty, starts from
# ordered straight worldlines; after moves every link has positive weight, no bead lies
# inside a core and no two rods have passed.
@testset "a dense gas of rods, a = $a, N = $N, L = $L, β = $β, M = $M" for a in (0.0, 0.2), (N, L, β, M) in
        ((16, 6.0, 1.0, 16), (24, 6.0, 1.0, 16), (16, 8.0, 4.0, 40), (32, 16.0, 1.0, 20))
    U = HardRodInteraction(a)
    s = System(NoPotential(), U; N, M, β, L, λ, dim = 1, seed = 1)
    @test PathIntegralMonteCarlo.check_invariants(s)
    @test isfinite(first(pair_sums(s, U, L, λ)))
    @test ordered(s)
    thermalise!(s, canonical_moves(s); steps = 200)
    @test PathIntegralMonteCarlo.check_invariants(s)
    total, closest = pair_sums(s, U, L, λ)
    @test isfinite(total)
    @test closest > a
    @test ordered(s)
end
