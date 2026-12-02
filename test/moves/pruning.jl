using PIMC, Test
import PIMC: pair_action, pair_action_derivative, hardcore_radius

# The contact interaction with its finite range, forwarded through a user-defined type that
# keeps the default infinite range, so no particle pair is ever skipped.
struct Unpruned <: PIMC.AbstractInteraction
    U::PIMC.ContactPropagator2D
end
pair_action(w::Unpruned, rr, rr′, dd, τ, λ) = pair_action(w.U, rr, rr′, dd, τ, λ)
pair_action_derivative(w::Unpruned, rr, rr′, dd, τ, λ) = pair_action_derivative(w.U, rr, rr′, dd, τ, λ)
hardcore_radius(w::Unpruned) = hardcore_radius(w.U)

canonical_moves() = (Displace(1.0), Reshape(6), Permute(6))
worm_moves() = (Displace(1.0), Reshape(6), OpenClose(8), AdvanceRecede(4), Swap(6))

function chain(U, moves)
    β, M, λ = 2.0, 16, 0.5
    s = System(HarmonicTrap(1.0), U; N = 8, M, β, L = 12.0, λ, seed = 11, initial_extent = 3.0)
    energy = ThermodynamicEnergy(s)
    thermalise!(s, moves; steps = 5_000)
    measure!(s, moves, (energy,); steps = 20_000)
    return copy(positions(s)), estimate(energy), map(acceptance_ratio, moves)
end

@testset "Skipping out-of-range pairs leaves the chain bit-identical ($name)" for (name, moves) in
    (("canonical moves", canonical_moves), ("worm moves", worm_moves))
    U = PIMC.prepare_interaction(ContactInteraction2D(2.0; rmax = 0.6, ngrid = 24), 2, 2.0 / 16, 0.5)
    @test PIMC.interaction_range(U) ≈ 0.6
    pruned, unpruned = chain(U, moves()), chain(Unpruned(U), moves())
    @test pruned[1] == unpruned[1]
    @test pruned[2] == unpruned[2]
    @test pruned[3] == unpruned[3]
    @test all(>(0), pruned[3])   # every move, the worm moves included, was accepted
end
