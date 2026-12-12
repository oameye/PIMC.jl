# An interaction that declares bead terms samples the chain of the same interaction without
# them bit for bit, under the canonical and the worm moves, and its energy agrees.
using PIMC, Test
import PIMC: AbstractInteraction, pair_action, pair_action_derivative, has_bead_terms, bead_term, bead_pair_action,
    bead_pair_action_derivative, interaction_range

# U(r) = κ r⁴ in the primitive approximation, with and without bead terms.
struct Quartic <: AbstractInteraction
    κ::Float64
end
struct BeadQuartic <: AbstractInteraction
    κ::Float64
end
struct RangedBeadQuartic <: AbstractInteraction
    κ::Float64
end
pair_action(U::Quartic, rr, rr′, dd, τ, λ) = -τ / 2 * (U.κ * rr^2 + U.κ * rr′^2)
pair_action_derivative(U::Quartic, rr, rr′, dd, τ, λ) = -(U.κ * rr^2 + U.κ * rr′^2) / 2
has_bead_terms(::Union{BeadQuartic, RangedBeadQuartic}) = true
bead_term(U::Union{BeadQuartic, RangedBeadQuartic}, rr) = U.κ * rr^2
bead_pair_action(U::Union{BeadQuartic, RangedBeadQuartic}, g, g′, τ) = -τ / 2 * (g + g′)
bead_pair_action_derivative(U::Union{BeadQuartic, RangedBeadQuartic}, g, g′, τ) = -(g + g′) / 2
pair_action(U::Union{BeadQuartic, RangedBeadQuartic}, rr, rr′, dd, τ, λ) =
    bead_pair_action(U, bead_term(U, rr), bead_term(U, rr′), τ)
pair_action_derivative(U::Union{BeadQuartic, RangedBeadQuartic}, rr, rr′, dd, τ, λ) =
    bead_pair_action_derivative(U, bead_term(U, rr), bead_term(U, rr′), τ)
interaction_range(::RangedBeadQuartic) = 2.0

function run_chain(U, ensemble, moves)
    s = System(HarmonicTrap(1.0), U; N = 4, M = 12, β = 2.0, L = 16.0, ensemble, seed = 7, initial_extent = 2.0)
    mv = moves(s)
    thermalise!(s, mv; steps = 3_000)
    energy = ThermodynamicEnergy(s)
    measure!(s, mv, (energy,); steps = 3_000, every = 5)
    return vec(positions(s)), estimate(energy).mean
end

@testset "bead terms: $label" for (label, ensemble, moves) in (
        ("canonical moves", Canonical(), s -> canonical_moves(s)),
        ("worm moves", GrandCanonical(0.0; capacity = 8), s -> worm_moves(s)),
    )
    @test run_chain(BeadQuartic(0.05), ensemble, moves) == run_chain(Quartic(0.05), ensemble, moves)
end

@testset "bead terms need an infinite range" begin
    @test_throws ArgumentError System(HarmonicTrap(1.0), RangedBeadQuartic(0.05); N = 2, M = 8, β = 2.0, L = 16.0, dim = 2)
end
