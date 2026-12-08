using PIMC, Test
using PIMC: estimate, measure!, acceptance_rate, positions

struct CountedHarmonic <: PIMC.AbstractInteraction
    κ::Float64
    gradient_calls::Base.RefValue{Int}
end

PIMC.pair_action(U::CountedHarmonic, rr, rr′, dd, τ, λ) = -τ * U.κ / 4 * (rr + rr′)
PIMC.pair_action_derivative(U::CountedHarmonic, rr, rr′, dd, τ, λ) = -U.κ / 4 * (rr + rr′)
PIMC.has_gradient(::CountedHarmonic) = true
PIMC.pair_gradient(U::CountedHarmonic, rr) = (U.gradient_calls[] += 1; U.κ)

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
        PIMC.observe!(ThermodynamicEnergy(s), s)
        U.gradient_calls[] = 0
        move = Displace(0.001)
        measure!(s, (move,), (); steps = 2)

        @test acceptance_rate(move) == 1
        @test U.gradient_calls[] == 2 * 2 * (2 - 1) * 4
        @test PIMC.check_invariants(s)
    end

    @testset "rejected displacements leave positions and cached energy unchanged" begin
        s, _ = counted_system(1)
        E = ThermodynamicEnergy(s)
        PIMC.observe!(E, s)
        PIMC.observe!(E, s)
        before_energy = estimate(E).mean
        before_positions = copy(positions(s))
        move = Displace(49.0)
        measure!(s, (move,), (); steps = 1)

        @test acceptance_rate(move) == 0
        @test positions(s) == before_positions
        PIMC.observe!(E, s)
        @test estimate(E).mean == before_energy
        @test PIMC.check_invariants(s)
    end
end
