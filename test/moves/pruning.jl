using PIMC, Test
import PIMC: pair_action, pair_action_derivative

# The contact interaction with its finite range, forwarded through a user-defined type that
# keeps the default infinite range, so no particle pair is ever skipped: every move lists
# every particle as near and evaluates, reads and stores the pair action of all of them.
struct Unpruned <: PIMC.AbstractInteraction
    U::PIMC.ContactPropagator
end
pair_action(w::Unpruned, rr, rr′, dd, τ, λ) = pair_action(w.U, rr, rr′, dd, τ, λ)
pair_action_derivative(w::Unpruned, rr, rr′, dd, τ, λ) = pair_action_derivative(w.U, rr, rr′, dd, τ, λ)
PIMC.is_exact_propagator(w::Unpruned) = PIMC.is_exact_propagator(w.U)

canonical_moves() = (Displace(1.0), Reshape(6), Permute(6))
worm_moves() = (Displace(1.0), Reshape(6), OpenClose(8), AdvanceRecede(4), Swap(6))

# A short contact range in a trap (most pairs in range), and in a homogeneous box of 24
# bosons, where a move lists a few of them as near. The grand-canonical chain inserts and
# removes worldlines next to listed and unlisted particles.
trap(U; seed) = System(HarmonicTrap(1.0), U; N = 8, M = 16, β = 2.0, L = 12.0, λ = 0.5, seed, initial_extent = 3.0)
box(U; seed) = System(NoPotential(), U; N = 24, M = 16, β = 2.0, L = 10.0, λ = 0.5, seed)
grand_canonical(U; seed) = System(
    NoPotential(), U; N = 12, M = 16, β = 2.0, L = 8.0, λ = 0.5, seed, ensemble = GrandCanonical(0.5; capacity = 40),
)

# The chain after `steps` steps, with a check of the cached pair actions, the zeros of
# out-of-range pairs and absent links included, after every 100. A stale cache that changes
# the chain between checks also breaks the bit-identical comparison of the two chains.
function chain(build, U, moves; seed, steps)
    s = build(U; seed)
    energy = ThermodynamicEnergy(s)
    thermalise!(s, moves; steps = steps ÷ 4)
    for _ in 1:(steps ÷ 100)
        measure!(s, moves, (energy,); steps = 100, every = 1)
        PIMC.check_invariants(s)
    end
    return (;
        positions = copy(positions(s)), permutation = collect(permutation(s)), N = nparticles(s),
        energy = estimate(energy), attempts = map(attempts, moves), rates = map(acceptance_rate, moves),
    )
end

U = PIMC.prepare_interaction(ContactInteraction(2.0; rmax = 0.6, ngrid = 24), 2, 2.0 / 16, 0.5)

@testset "Skipping out-of-range pairs leaves the chain bit-identical ($name, $moves, seed $seed)" for
    (name, build, steps) in (("trap", trap, 5_000), ("box", box, 3_000)),
        moves in (canonical_moves, worm_moves), seed in (11, 12)

    @test PIMC.interaction_range(U) ≈ 0.6
    pruned, unpruned = chain(build, U, moves(); seed, steps), chain(build, Unpruned(U), moves(); seed, steps)
    @test pruned == unpruned
    @test all(>(0), pruned.rates)   # every move, the worm moves included, was accepted
end

@testset "Skipping out-of-range pairs leaves the grand-canonical chain bit-identical (seed $seed)" for seed in (11, 12)
    moves() = (Displace(1.0), Reshape(6), OpenClose(8; sector_weight = 0.3), AdvanceRecede(4), Swap(6))
    pruned = chain(grand_canonical, U, moves(); seed, steps = 3_000)
    unpruned = chain(grand_canonical, Unpruned(U), moves(); seed, steps = 3_000)
    @test pruned == unpruned
    @test all(>(0), pruned.rates)
    @test pruned.N != 12   # worldlines were inserted or removed
end

# Long exchange cycles in a dense box, with Displace dominating the chain: a shifted cycle has
# members out of range of each other, whose links the move skips, and Permute exchanges tails
# next to particles out of range of both worldlines.
@testset "Skipping out-of-range pairs within a shifted cycle leaves the chain bit-identical (seed $seed)" for seed in (11, 12)
    dense(U; seed) = System(NoPotential(), U; N = 24, M = 16, β = 2.0, L = 7.0, λ = 0.5, seed)
    function cycles_chain(U)
        s = dense(U; seed)
        moves = (Displace(1.0; weight = 4), Reshape(6), Permute(6))
        cycles = PermutationCycles(s)
        thermalise!(s, moves; steps = 2_000)
        for _ in 1:30
            measure!(s, moves, (cycles,); steps = 100, every = 1)
            PIMC.check_invariants(s)
        end
        lengths, fractions = distribution(cycles)
        return (; positions = copy(positions(s)), permutation = collect(permutation(s)), long = sum(fractions[4:end]))
    end
    pruned, unpruned = cycles_chain(U), cycles_chain(Unpruned(U))
    @test pruned == unpruned
    @test pruned.long > 0.1   # a tenth of the particles sat in cycles of four or more
end
