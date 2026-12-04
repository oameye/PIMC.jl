# Two particles in a one-dimensional trap with the contact interaction g δ(x₁ - x₂), against
# the exact finite-M result of the sampled weight: the centre of mass is a free ring polymer
# in the trap and the relative coordinate a chain with the exact relative propagator and the
# primitive trap action (`trapped_pair` in test/helpers/lieb_liniger.jl). The reference
# builds the relative propagator from its eigenstates, not from the package's closed form,
# and takes the energy as a difference of ln Z in τ, not from `pair_action_derivative`.
using PIMC, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))
include(joinpath(@__DIR__, "..", "helpers", "lieb_liniger.jl"))

const β, M, λ, X = 1.0, 10, 0.5, 10.0
exact(g; bosons, n = 201) = trapped_pair(g, β, M; λ, n, X, bosons)

# The relative grid has a kink at contact, on a node, and ends at |x| = 10, where the relative
# density is below e⁻²⁰. The reference needs to be exact only to well below the statistical
# errors of about 10⁻²: grids of 151 and 201 points agree to 10⁻⁵, and to 10⁻⁴ is required.
@testset "Reference converges in the grid" begin
    for g in (2.0, Inf)
        coarse, fine = exact(g; bosons = true, n = 151), exact(g; bosons = true)
        @test coarse.energy ≈ fine.energy atol = 1.0e-4
        @test coarse.exchange ≈ fine.exchange atol = 1.0e-4
    end
end

# g = Inf is the hard core, HardRodInteraction(0)
function trapped_run(g, build, seed; steps = 1_000_000)
    U = isinf(g) ? HardRodInteraction(0) : LiebLinigerInteraction(g)
    s = System(HarmonicTrap(1.0), U; N = 2, M, β, L = 16.0, λ, dim = 1, seed, initial_extent = 2.0)
    E, C = sample!(s, build(s), (ThermodynamicEnergy(s), PermutationCycles(s)); steps)
    return estimate(E), estimate(C)
end

@testset "Lieb-Liniger pair in a trap, bosons, g = 2, $name moves" for (name, build, seed) in
    (("canonical", canonical_moves, 51), ("worm", worm_moves, 52))
    ref = exact(2.0; bosons = true)
    E, C = trapped_run(2.0, build, seed)
    @info "Lieb-Liniger pair in a trap, g = 2, $name moves" ref E C
    @test agrees(E, ref.energy)
    @test agrees(C, ref.exchange)
    # the exchange lies between the free and the hard-core values
    @test !agrees(C, exchange_probability(β, M, 1))
end

@testset "Tonks pair in a trap, bosons: no exchange, the energy of the hard core" begin
    ref = exact(Inf; bosons = true)
    @test ref.exchange < 1.0e-12
    E, C = trapped_run(Inf, canonical_moves, 53)
    @info "Tonks pair in a trap" ref E C
    @test agrees(E, ref.energy)
    @test C.mean == 0
end
