# The worm moves under the Takahashi-Imada action with a pair potential
# (docs/derivations.md §17): the gap distribution P(g | G) of two distinguishable particles
# on a ring against the transfer matrix of the pair. Beads enter and leave the slices here,
# and with them the force they carry and the force they exert on the other particle, which
# the energy of the closed configurations barely sees for a recede.
#
# The potential and the pair potential are cosines with the period of the ring, so the weight
# is smooth across the box and a grid of a few dozen points per coordinate is exact to
# rounding. The potential takes both signs, so the acceptance of a recede falls below one.
# The time step is large, which makes the force term of the order of the potential term.
using PathIntegralMonteCarlo, Test
using LinearAlgebra: Diagonal, kron, tr
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "worm_references.jl"))

struct CosineWell <: PathIntegralMonteCarlo.AbstractPotential
    depth::Float64
    k::Float64
end
PathIntegralMonteCarlo.potential(V::CosineWell, x::AbstractVector{Float64}) = -V.depth * sum(a -> cos(V.k * a), x)
PathIntegralMonteCarlo.virial(V::CosineWell, x::AbstractVector{Float64}) = V.depth * V.k * sum(a -> a * sin(V.k * a), x)
PathIntegralMonteCarlo.has_gradient(::CosineWell) = true
function PathIntegralMonteCarlo.potential_and_gradient!(g::AbstractVector{Float64}, V::CosineWell, x::AbstractVector{Float64})
    g .= V.depth .* V.k .* sin.(V.k .* x)
    return PathIntegralMonteCarlo.potential(V, x)
end

# U(r) = u (1 - cos(k r)) in the primitive approximation, with U′(r)/r for the total force.
struct CosinePair <: PathIntegralMonteCarlo.AbstractInteraction
    u::Float64
    k::Float64
end
pair_potential(U::CosinePair, rr) = U.u * (1 - cos(U.k * sqrt(rr)))
PathIntegralMonteCarlo.pair_action(U::CosinePair, rr, rr′, dd, τ, λ) = -τ / 2 * (pair_potential(U, rr) + pair_potential(U, rr′))
PathIntegralMonteCarlo.pair_action_derivative(U::CosinePair, rr, rr′, dd, τ, λ) = -(pair_potential(U, rr) + pair_potential(U, rr′)) / 2
PathIntegralMonteCarlo.has_gradient(::CosinePair) = true
PathIntegralMonteCarlo.pair_gradient(U::CosinePair, rr) = rr > 1.0e-16 ? U.u * U.k * sin(U.k * sqrt(rr)) / sqrt(rr) : U.u * U.k^2

"""
Exact P(g | G), g = 1..`mbar`, of two distinguishable particles in one dimension on the ring
of side `L`, one of them open, under the action `action`. Particle 2 is a closed ring of M
beads. Particle 1 is present on the M - g + 1 slices from its tail to its head, where the
slice carries the two-particle factor, with half the pair potential for each of its links at
that bead, and absent on the g - 1 slices of the gap, where particle 2 is alone. Every
placement of the head has the same weight, so one placement gives the distribution.
"""
function pair_gap_distribution(V::CosineWell, U::CosinePair, action; L, λ, τ, M, mbar, n = 28, images = 8)
    dx = L / n
    x = [-L / 2 + (i - 0.5) * dx for i in 1:n]
    wrapped(r) = r - L * round(r / L)
    c = action isa TakahashiImada ? τ^3 * λ / 12 : 0.0
    v(a) = -V.depth * cos(V.k * a)
    dv(a) = V.depth * V.k * sin(V.k * a)
    u(r) = U.u * (1 - cos(U.k * r))
    du(r) = U.u * U.k * sin(U.k * r)
    ρ(r) = sum(exp(-(r + m * L)^2 / (4 * λ * τ)) for m in (-images):images) / sqrt(4π * λ * τ)
    K = [ρ(x[i] - x[j]) * dx for i in 1:n, j in 1:n]
    alone = Diagonal([exp(-τ * v(a) - c * dv(a)^2) for a in x])
    # index (i2 - 1) n + i1 of the pair: kron(A2, A1) acts with A1 on particle 1
    both(links) = Diagonal(
        [
            begin
                r = wrapped(a1 - a2)
                exp(-τ * (v(a1) + v(a2)) - τ / 2 * links * u(r) - c * ((dv(a1) + du(r))^2 + (dv(a2) - du(r))^2))
            end for a2 in x for a1 in x
        ]
    )
    K2 = kron(K, K)
    weights = map(1:mbar) do g
        ℓ = M - g
        joint = both(1) * K2 * (ℓ == 1 ? both(1) : (both(2) * K2)^(ℓ - 1) * both(1))
        # the ends of particle 1 are free: sum over its coordinate at the head and at the tail
        reduced = [sum(joint[(i - 1) * n + a, (j - 1) * n + b] for a in 1:n, b in 1:n) for i in 1:n, j in 1:n]
        tr(K * (alone * K)^(g - 1) * reduced)
    end
    return weights ./ sum(weights)
end

"""Sampled P(g | G) with errors from the spread over independent replicas."""
function gap_sample(build, moves; mbar, replicas = 24, samples = 10_000)
    P = zeros(mbar, replicas)
    for r in 1:replicas
        s = build(r)
        mv = moves()
        measure!(s, mv, (); steps = 20_000)
        for _ in 1:samples
            measure!(s, mv, (); steps = 5)
            sector(s) == Sector.G && (P[worm_gap(s), r] += 1)
        end
        P[:, r] ./= sum(view(P, :, r))
    end
    return map(1:mbar) do g
        m = sum(view(P, g, :)) / replicas
        (m, sqrt(sum(abs2, view(P, g, :) .- m) / (replicas - 1) / replicas))
    end
end

const β, M, L, λ, mbar = 4.0, 4, 3.0, 0.5, 3
const V, U = CosineWell(1.5, 2π / L), CosinePair(1.0, 2π / L)

@testset "The reference separates the actions and the force of the pair" begin
    P(action, U) = pair_gap_distribution(V, U, action; L, λ, τ = β / M, M, mbar)
    # converged on the grid
    @test P(TakahashiImada(), U) ≈ pair_gap_distribution(V, U, TakahashiImada(); L, λ, τ = β / M, M, mbar, n = 20) rtol = 1.0e-9
    @test maximum(abs, P(TakahashiImada(), U) .- P(Primitive(), U)) > 0.02
    # without the pair potential the two particles are independent, and the gap distribution
    # is that of one particle
    τ = β / M
    W(a) = -V.depth * cos(V.k * a) + τ^2 * λ / 12 * (V.depth * V.k * sin(V.k * a))^2
    _, open, _ = coordinate_chains(W, τ, L, λ, M - 1; n = 36, images = 8)
    one = [open[M - g] for g in 1:mbar]
    @test P(TakahashiImada(), CosinePair(0.0, 2π / L)) ≈ one ./ sum(one) rtol = 1.0e-9
end

@testset "Gap distribution of the worm, $(nameof(typeof(action)))" for (action, seed) in ((Primitive(), 21_000), (TakahashiImada(), 22_000))
    build(r) = System(V, U; N = 2, M, β, L, dim = 1, λ, action, seed = seed + r)
    moves() = (OpenClose(mbar; sector_weight = 0.3, weight = 2), AdvanceRecede(2; weight = 4), Reshape(2), Displace(0.5))
    sampled = gap_sample(build, moves; mbar)
    exact = pair_gap_distribution(V, U, action; L, λ, τ = β / M, M, mbar)
    other = pair_gap_distribution(V, U, action isa Primitive ? TakahashiImada() : Primitive(); L, λ, τ = β / M, M, mbar)
    pulls = [(sampled[g][1] - exact[g]) / sampled[g][2] for g in 1:mbar]
    @info "gap distribution, total force" action exact = repr(round.(exact; sigdigits = 4)) other = repr(round.(other; sigdigits = 4)) pulls = repr(round.(pulls; digits = 2))
    # 3 comparisons with errors from 24 replicas: 5 errors each, as in worm_head_tail.jl
    @test all(agrees(sampled[g], exact[g]; nσ = 5) for g in 1:mbar)
    @test !all(agrees(sampled[g], other[g]; nσ = 5) for g in 1:mbar)
end
