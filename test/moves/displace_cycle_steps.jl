# Displace shifts a whole permutation cycle, which keeps the separations between its members
# only up to rounding. Where the pair action has a step (a hard core, the edge of a table), a
# rounding of one unit in the last place can cross it, and the move must then see the change
# of the action within the cycle. A real step is crossed too rarely to test, so this
# interaction puts one at every few units in the last place of |r|²: a link is impossible
# when the three lowest bits of |r|² are zero. Its energy derivative is NaN there, so a single
# measurement of a configuration of zero weight makes the energy estimate NaN.
using PathIntegralMonteCarlo, Test
using PathIntegralMonteCarlo: check_invariants

struct RoundingSteps <: PathIntegralMonteCarlo.AbstractInteraction end

impossible(rr) = reinterpret(UInt64, rr) & 0x07 == 0
PathIntegralMonteCarlo.pair_action(::RoundingSteps, rr, rr′, dd, τ, λ) = impossible(rr) ? -Inf : 0.0
PathIntegralMonteCarlo.pair_action_derivative(::RoundingSteps, rr, rr′, dd, τ, λ) = impossible(rr) ? NaN : 0.0

@testset "Displace never accepts a configuration of zero weight within its cycle" begin
    s = System(HarmonicTrap(1.0), RoundingSteps(); N = 2, M = 4, β = 4.0, L = 16.0, seed = 5, initial_extent = 1.0)
    # thermalise until the two particles form one exchange cycle, so that every pair link
    # lies within the cycle that Displace shifts
    for _ in 1:100
        thermalise!(s, (Reshape(3), Permute(3)); steps = 1_000)
        permutation(s) == [2, 1] && break
    end
    @test permutation(s) == [2, 1]
    # a short step keeps the acceptance high, and every accepted shift is measured
    move = Displace(0.3)
    E = ThermodynamicEnergy(s)
    measure!(s, (move,), (E,); steps = 20_000, every = 1)
    @test acceptance_rate(move) > 0.5
    @test isfinite(estimate(E).mean)
    @test check_invariants(s)
end
