# Two particles with the inverse-square interaction g/r² in a harmonic trap, in one, two and
# three dimensions. The exact finite-M energy, virial energy and exchange follow from the
# relative spectrum t^{2n + νℓ + 1} per partial wave (`trapped_inverse_square_pair` in
# test/helpers/inverse_square.jl), so the comparison has no time-step error. In one dimension,
# three Calogero particles are checked against the continuum spectrum, where the pair product
# and the trap carry a time-step error.
using PIMC, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))
include(joinpath(@__DIR__, "..", "helpers", "inverse_square.jl"))

const β, M, λ = 1.0, 4, 0.5

function trapped_run(g, dim, build, seed; N = 2, M = M, steps = 300_000)
    s = System(HarmonicTrap(1.0), InverseSquareInteraction(g); N, M, β, L = 12.0, λ, dim, seed, initial_extent = 1.0)
    E, C = sample!(s, build(s), (ThermodynamicEnergy(s), PermutationCycles(s)); steps)
    return estimate(E), estimate(C)
end

# α = 2, g = 2λ α(α - 1) = 2: the relative levels lie α - 1 = 1 above those of two free
# fermions, the limit g → 0 of the interaction (ν → 1/2).
@testset "Calogero pair in one dimension, $name moves" for (name, build, seed) in
    (("canonical", canonical_moves, 61), ("worm", worm_moves, 62))
    ref = trapped_inverse_square_pair(2.0, β, M, 1; bosons = true)
    fermions = trapped_inverse_square_pair(1.0e-12, β, M, 1; bosons = true)
    E, C = trapped_run(2.0, 1, build, seed; steps = 1_000_000)
    @info "Calogero pair, $name moves" ref E C
    @test agrees(E, ref.energy)
    @test !agrees(E, fermions.energy)
    @test C.mean == 0   # the worldlines cannot cross
end

@testset "inverse-square pair in $dim dimensions, bosons, g = 1" for (dim, seed) in ((2, 63), (3, 64))
    ref = trapped_inverse_square_pair(1.0, β, M, dim; bosons = true)
    E, C = trapped_run(1.0, dim, canonical_moves, seed)
    @info "inverse-square pair, d = $dim" ref E C
    @test agrees(E, ref.energy)
    @test agrees(C, ref.exchange)
    # the exchange lies far below that of free bosons
    @test !agrees(C, exchange_probability(β, M, dim))
end

@testset "inverse-square pair in two dimensions, bosons, g = 1, worm moves" begin
    ref = trapped_inverse_square_pair(1.0, β, M, 2; bosons = true)
    E, C = trapped_run(1.0, 2, worm_moves, 65)
    @info "inverse-square pair, d = 2, worm moves" ref E C
    @test agrees(E, ref.energy)
    @test agrees(C, ref.exchange)
end

@testset "inverse-square pair virial energy in two dimensions" begin
    ref = trapped_inverse_square_pair(1.0, β, M, 2; bosons = true)
    s = System(HarmonicTrap(1.0), InverseSquareInteraction(1.0); N = 2, M, β, L = 13.0, λ, dim = 2, seed = 66, initial_extent = 1.0)
    E, V = sample!(s, canonical_moves(s), (ThermodynamicEnergy(s), VirialEnergy(s)); steps = 1_000_000)
    @info "inverse-square pair virial energy" exact = ref.energy thermodynamic = estimate(E) virial = estimate(V)
    @test agrees(estimate(E), ref.energy)
    @test agrees(estimate(V), ref.energy)
end

# Three Calogero particles, α = 2, in the trap: E = ω(N/2 + α N(N - 1)/2) plus the excitations
# of N free bosons with quanta jω, j = 1..N. At M = 8 the sampled energy lies below it by
# 0.015 ± 0.005 (2·10⁷ steps), of which the trap's primitive action gives about 0.01, as it
# gives 0.0065 for the pair; at M = 32 the bias is expected near 0.001, against the
# statistical error of 0.04.
@testset "three Calogero particles in one dimension against the continuum" begin
    N, α = 3, 2.0
    exact = N / 2 + α * N * (N - 1) / 2 + sum(j / expm1(β * j) for j in 1:N)
    s = System(HarmonicTrap(1.0), InverseSquareInteraction(2λ * α * (α - 1)); N, M = 32, β, L = 20.0, λ, dim = 1, seed = 66, initial_extent = 2.0)
    E, = sample!(s, canonical_moves(s), (ThermodynamicEnergy(s),); steps = 1_000_000)
    E = estimate(E)
    @info "three Calogero particles" exact E
    @test agrees(E, exact)
end
