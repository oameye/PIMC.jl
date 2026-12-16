using PathIntegralMonteCarlo, Test
using PathIntegralMonteCarlo: estimate, measure!, acceptance_rate, positions

struct CountedHarmonic <: PathIntegralMonteCarlo.AbstractInteraction
    κ::Float64
    gradient_calls::Base.RefValue{Int}
end

PathIntegralMonteCarlo.pair_action(U::CountedHarmonic, rr, rr′, dd, τ, λ) = -τ * U.κ / 4 * (rr + rr′)
PathIntegralMonteCarlo.pair_action_derivative(U::CountedHarmonic, rr, rr′, dd, τ, λ) = -U.κ / 4 * (rr + rr′)
PathIntegralMonteCarlo.has_gradient(::CountedHarmonic) = true
PathIntegralMonteCarlo.pair_gradient(U::CountedHarmonic, rr) = (U.gradient_calls[] += 1; U.κ)

function counted_system(seed)
    U = CountedHarmonic(0.5, Ref(0))
    s = System(
        HarmonicTrap(1.0), U; N = 2, M = 4, β = 2.0, L = 100.0,
        action = TakahashiImada(), seed, initial_extent = 1.0,
    )
    return s, U
end

@testset "Proposal force cache" begin
    @testset "accepted displacements reuse committed slice forces" begin
        s, U = counted_system(1)
        PathIntegralMonteCarlo.observe!(ThermodynamicEnergy(s), s)
        U.gradient_calls[] = 0
        move = Displace(0.001)
        measure!(s, (move,), (); steps = 2)

        @test acceptance_rate(move) == 1
        @test U.gradient_calls[] == 2 * 2 * (2 - 1) * 4
        @test PathIntegralMonteCarlo.check_invariants(s)
    end

    @testset "rejected displacements leave positions and cached energy unchanged" begin
        s, _ = counted_system(1)
        E = ThermodynamicEnergy(s)
        PathIntegralMonteCarlo.observe!(E, s)
        PathIntegralMonteCarlo.observe!(E, s)
        before_energy = estimate(E).mean
        before_positions = copy(positions(s))
        move = Displace(49.0)
        measure!(s, (move,), (); steps = 1)

        @test acceptance_rate(move) == 0
        @test positions(s) == before_positions
        PathIntegralMonteCarlo.observe!(E, s)
        @test estimate(E).mean == before_energy
        @test PathIntegralMonteCarlo.check_invariants(s)
    end
end

# A pair potential whose gradient coefficient depends on the separation, so that a force column
# left with the wrong label shows.
struct GaussianPair <: PathIntegralMonteCarlo.AbstractInteraction
    g::Float64
    a::Float64
end

gaussian(U::GaussianPair, rr) = U.g * exp(-rr / (2 * U.a^2))
PathIntegralMonteCarlo.pair_action(U::GaussianPair, rr, rr′, dd, τ, λ) = -τ / 2 * (gaussian(U, rr) + gaussian(U, rr′))
PathIntegralMonteCarlo.pair_action_derivative(U::GaussianPair, rr, rr′, dd, τ, λ) = -(gaussian(U, rr) + gaussian(U, rr′)) / 2
PathIntegralMonteCarlo.has_gradient(::GaussianPair) = true
PathIntegralMonteCarlo.pair_gradient(U::GaussianPair, rr) = -gaussian(U, rr) / U.a^2

# Every slice is loaded by the energy after each step, and the committed forces are compared
# with a recomputation, so a relabelling, insertion or removal that leaves a column behind is
# found at the step that made it.
@testset "committed forces after every step, $name" for (name, build, moves) in (
        (
            "Permute",
            () -> System(HarmonicTrap(1.0), GaussianPair(2.0, 0.5); N = 4, M = 6, β = 2.0, L = 100.0, action = TakahashiImada(), seed = 7, initial_extent = 1.0),
            s -> (Displace(0.5), Reshape(3), Permute(3; weight = 6)),
        ),
        (
            "grand-canonical worm",
            () -> System(
                HarmonicTrap(1.0), GaussianPair(2.0, 0.5); N = 2, M = 6, β = 2.0, L = 100.0, dim = 2,
                action = TakahashiImada(), seed = 8, initial_extent = 1.0, ensemble = GrandCanonical(1.0; capacity = 4),
            ),
            worm_moves,
        ),
    )
    s = build()
    mv = moves(s)
    E = ThermodynamicEnergy(s)
    @test all(1:3_000) do _
        measure!(s, mv, (E,); steps = 1)
        PathIntegralMonteCarlo.check_invariants(s)
    end
end
