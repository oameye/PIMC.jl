using PIMC, Test
import PIMC: pair_action, pair_action_derivative, hardcore_radius

# The contact interaction with its finite range, forwarded through a user-defined type that
# keeps the default infinite range, so no particle pair is ever skipped.
struct Unpruned <: AbstractInteraction
    U::PIMC.ContactPropagator2D
end
pair_action(w::Unpruned, rr, rr′, dd, τ, λ) = pair_action(w.U, rr, rr′, dd, τ, λ)
pair_action_derivative(w::Unpruned, rr, rr′, dd, τ, λ) = pair_action_derivative(w.U, rr, rr′, dd, τ, λ)
hardcore_radius(w::Unpruned) = hardcore_radius(w.U)

function chain(U)
    β, M, λ = 2.0, 16, 0.5
    s = System(HarmonicTrap(1.0), U; N = 8, M, β, L = 6.0, λ, seed = 11, initial_extent = 3.0)
    moves = (CenterOfMass(1.0), Reshape(6), Swap(6))
    energy = Energy()
    thermalise!(s, moves, 5_000)
    run!(s, moves, 20_000, (energy,))
    return copy(positions(s)), estimate(energy), map(acceptance_ratio, moves)
end

@testset "Skipping out-of-range pairs leaves the chain bit-identical" begin
    U = PIMC.prepare_interaction(ContactInteraction2D(2.0; rmax = 0.6, ngrid = 24), 2, 2.0 / 16, 0.5)
    @test PIMC.interaction_range(U) ≈ 0.6
    pruned, unpruned = chain(U), chain(Unpruned(U))
    @test pruned[1] == unpruned[1]
    @test pruned[2] == unpruned[2]
    @test pruned[3] == unpruned[3]
end
