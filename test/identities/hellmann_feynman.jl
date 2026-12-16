# Hellmann-Feynman at fixed M. With the primitive action a parameter g of the potential
# enters the path weight as exp(-τ Σⱼ V(xⱼ; g)), so for the discretised partition function
#
#   ∂F_M/∂g = -(1/β) ∂ ln Z_M/∂g = ⟨(1/M) Σⱼ ∂V/∂g (xⱼ)⟩,
#
# exactly, for every M: the slice average of ∂H/∂g equals the derivative of the finite-M
# free energy, not of the continuum one. The right-hand side is sampled; the left-hand side
# is a central difference of the closed-form ln Z_M, which tests the mean of a coordinate
# observable against the partition function itself.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "distributions.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))

central(f, x; h = 1.0e-4) = (f(x + h) - f(x - h)) / 2h
scaled(e, c) = (; mean = e.mean * c, error = e.error * c, e.effective_samples)

# ln Z_M of two particles in the d-dimensional trap with pair potential κ r²/2, up to a
# κ-independent constant: centre of mass (ω = 1) and relative coordinate (ω² = 1 + 2κ),
# the latter periodic for the identity and antiperiodic for the exchange.
function pair_lnz(β, M, d, κ; bosons::Bool)
    τ = β / M
    identity = d * mode_lnz(periodic(M), τ, relative_ω(κ))
    bosons || return identity
    return log(exp(identity) + exp(d * mode_lnz(antiperiodic(M), τ, relative_ω(κ))))
end

@testset "Hellmann-Feynman, pair coupling, $(bosons ? "bosons" : "distinguishable")" for bosons in (false, true)
    # ∂U/∂κ = r²/2 for the one pair, so ∂F_M/∂κ = ⟨r²⟩/2 with the slice-averaged ⟨r²⟩.
    β, M, κ = 1.0, 10, 2.0
    s = System(HarmonicTrap(1.0), HarmonicInteraction(κ); N = 2, M, β, L = 200.0, dim = 2, λ = 0.5, seed = 41 + bosons, initial_extent = 2.0)
    moves = bosons ? (Displace(1.0), Reshape(5), Permute(5)) : (Displace(1.0), Reshape(5))
    (G,) = sample!(s, moves, (PairDistance(s),))
    exact = central(k -> -pair_lnz(β, M, 2, k; bosons) / β, κ)
    sampled = scaled(estimate(G), 1 / 2)
    @info "∂F/∂κ" bosons exact sampled
    @test exact ≈ exact_pair_r2(β, M, 2; κ, bosons) / 2 rtol = 1.0e-6
    @test agrees(sampled, exact)
end

# Slice average of Σₚ |xₚ|², read through the public observable interface so that the test
# does not share an estimator with the energy tests.
struct SquaredRadius
    acc::PathIntegralMonteCarlo.BinningAccumulator
end
SquaredRadius() = SquaredRadius(PathIntegralMonteCarlo.BinningAccumulator())
PathIntegralMonteCarlo.observe!(o::SquaredRadius, s::System) = (push!(o.acc, sum(abs2, positions(s)) / nslices(s)); nothing)

@testset "Hellmann-Feynman, trap stiffness, bosons, N = $N" for N in (1, 3)
    # V = k |x|²/2 per particle, so ∂F_M/∂k = ⟨Σₚ |xₚ|²⟩/2 with the slice average.
    β, M, k = 2.0, 8, 1.5
    s = System(HarmonicTrap(k); N, M, β, L = 200.0, dim = 2, λ = 0.5, seed = 43 + N, initial_extent = 2.0)
    (R2,) = sample!(s, canonical_moves(s), (SquaredRadius(),))
    exact = central(q -> -first(trapped_boson_cycles(β, M, 2, N; ω = sqrt(q))) / β, k)
    sampled = scaled(estimate(R2.acc), 1 / 2)
    @info "∂F/∂k" N exact sampled
    @test agrees(sampled, exact)
end
