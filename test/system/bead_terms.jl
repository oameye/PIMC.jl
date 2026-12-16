# An interaction that declares bead terms samples the chain of the same interaction without
# them bit for bit, under the canonical and the worm moves, and its energy agrees. The shipped
# PrimitivePairInteraction is one such interaction.
using PathIntegralMonteCarlo, Test
import PathIntegralMonteCarlo: AbstractInteraction, AbstractPairPotential, pair_potential, pair_action, pair_action_derivative, has_bead_terms, bead_term, bead_pair_action,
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

# U(r) = κ r²/2 as a pair potential: the primitive interaction of it is the harmonic one.
struct Parabola <: AbstractPairPotential
    κ::Float64
end
pair_potential(V::Parabola, r::Float64) = V.κ * r^2 / 2

# The primitive Aziz action written by hand, without bead terms.
struct PlainAziz <: AbstractInteraction
    rmax::Float64
end
plain_aziz(U::PlainAziz, rr) = rr > U.rmax^2 ? 0.0 : pair_potential(AzizPotential(), sqrt(rr))
pair_action(U::PlainAziz, rr, rr′, dd, τ, λ) = -τ / 2 * (plain_aziz(U, rr) + plain_aziz(U, rr′))
pair_action_derivative(U::PlainAziz, rr, rr′, dd, τ, λ) = -(plain_aziz(U, rr) + plain_aziz(U, rr′)) / 2

@testset "PrimitivePairInteraction" begin
    @testset "action of a parabola equals the harmonic one" begin
        U, H = PrimitivePairInteraction(Parabola(0.7); rmax = 100.0), HarmonicInteraction(0.7)
        for (rr, rr′) in ((0.3, 0.5), (2.0, 0.1), (0.0, 1.5))
            @test pair_action(U, rr, rr′, 0.0, 0.1, 0.5) ≈ pair_action(H, rr, rr′, 0.0, 0.1, 0.5) rtol = 1.0e-13
            @test pair_action_derivative(U, rr, rr′, 0.0, 0.1, 0.5) ≈ pair_action_derivative(H, rr, rr′, 0.0, 0.1, 0.5) rtol = 1.0e-13
        end
    end
    @testset "cutoff" begin
        U = PrimitivePairInteraction(Parabola(1.0); rmax = 1.0)
        @test pair_action(U, 1.5, 4.0, 0.0, 0.1, 0.5) == 0.0
        @test pair_action(U, 0.25, 4.0, 0.0, 0.1, 0.5) == -0.1 / 2 * (0.25 / 2)
    end
    @testset "arguments" begin
        @test_throws ArgumentError PrimitivePairInteraction(HardCorePotential(0.5); rmax = 2.0)
        @test_throws ArgumentError PrimitivePairInteraction(AzizPotential(); rmax = Inf)
        @test_throws ArgumentError PrimitivePairInteraction(AzizPotential(); rmax = 0.0)
    end
    @testset "chain of helium equals the one without bead terms: $label" for (label, ensemble, moves) in (
            ("canonical moves", Canonical(), s -> canonical_moves(s)),
            ("worm moves", GrandCanonical(0.0; capacity = 8), s -> worm_moves(s)),
        )
        function chain(U)
            s = System(NoPotential(), U; N = 4, M = 12, β = 0.5, L = 7.2, dim = 3, λ = 6.0596, ensemble, seed = 7)
            mv = moves(s)
            thermalise!(s, mv; steps = 3_000)
            energy = ThermodynamicEnergy(s)
            measure!(s, mv, (energy,); steps = 3_000, every = 5)
            return vec(positions(s)), estimate(energy).mean
        end
        @test chain(PrimitivePairInteraction(AzizPotential(); rmax = 3.5)) == chain(PlainAziz(3.5))
    end
end
