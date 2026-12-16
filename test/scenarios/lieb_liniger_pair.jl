# Two particles in a one-dimensional trap with the Lieb-Liniger or hard-rod pair propagator,
# against the exact finite-M result of the sampled weight. The virial estimator uses the
# endpoint derivative of each exact pair link; the reference takes the energy as a difference
# of ln Z in τ, independently of `pair_action_derivative` and `pair_action_virial`.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))
include(joinpath(@__DIR__, "..", "helpers", "lieb_liniger.jl"))

const β, M, λ, X = 1.0, 10, 0.5, 10.0
exact(g; bosons, n = 201) = trapped_pair(g, β, M; n, X, bosons)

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
    E, V, C = sample!(s, build(s), (ThermodynamicEnergy(s), VirialEnergy(s), PermutationCycles(s)); steps)
    return estimate(E), estimate(V), estimate(C)
end

@testset "Lieb-Liniger pair in a trap, bosons, g = 2, $name moves" for (name, build, seed) in
    (("canonical", canonical_moves, 51), ("worm", worm_moves, 52))
    ref = exact(2.0; bosons = true)
    E, V, C = trapped_run(2.0, build, seed)
    @info "Lieb-Liniger pair in a trap, g = 2, $name moves" ref E V C
    @test agrees(E, ref.energy)
    @test agrees(V, ref.energy)
    @test agrees(C, ref.exchange)
    # the exchange lies between the free and the hard-core values
    @test !agrees(C, exchange_probability(β, M, 1))
end

@testset "Tonks pair in a trap, bosons: no exchange, the energy of the hard core" begin
    ref = exact(Inf; bosons = true)
    @test ref.exchange < 1.0e-12
    E, V, C = trapped_run(Inf, canonical_moves, 53)
    @info "Tonks pair in a trap" ref E V C
    @test agrees(E, ref.energy)
    @test agrees(V, ref.energy)
    @test C.mean == 0
end

const rod_length = 0.3
const rod_ref = trapped_hard_rod_pair(rod_length, β, M; n = 100, X)

@testset "Hard-rod reference converges" begin
    coarse = trapped_hard_rod_pair(rod_length, β, M; n = 50, X)
    @test coarse.energy ≈ rod_ref.energy atol = 1.0e-4
end

@testset "Hard rods in a trap, $name moves" for (name, moves) in (
        ("canonical", canonical_moves),
        ("Displace-dominated", s -> (Displace(1.0; weight = 20), Reshape(5), Permute(5))),
    )
    s = System(HarmonicTrap(1.0), HardRodInteraction(rod_length); N = 2, M, β, L = 16.0, λ, dim = 1, seed = 77, initial_extent = 2.0)
    E, V, C = sample!(s, moves(s), (ThermodynamicEnergy(s), VirialEnergy(s), PermutationCycles(s)); steps = 1_000_000)
    @info "Hard rods in a trap, $name moves" rod_ref E V C
    @test agrees(estimate(E), rod_ref.energy)
    @test agrees(estimate(V), rod_ref.energy)
    @test estimate(C).mean == 0
end
