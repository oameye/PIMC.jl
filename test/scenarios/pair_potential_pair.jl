# Two particles in a one-dimensional trap with a pair potential whose pair action is squared
# and tabulated (`PairPotentialInteraction`), against the exact finite-M result of the
# sampled weight: the transfer matrix of the relative coordinate with the same tabulated
# action (`trapped_pair_transfer` in test/helpers/pair_potentials.jl). The reference takes
# the energy as a difference of ln Z over tables prepared at τ ± ϵ, so the sampled
# `ThermodynamicEnergy` also checks that the derivative table is the derivative of the action
# table. Every move changes pair links; the runs use the canonical and the worm sets, and
# the canonical set with each of its moves dominating.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))
include(joinpath(@__DIR__, "..", "helpers", "pair_potentials.jl"))

const β, M, λ = 1.0, 10, 0.5
const soft = PairPotentialInteraction(GaussianPairPotential(4.0, 0.5); rmax = 3.5, ngrid = 60)
const rods = PairPotentialInteraction(HardCorePotential(0.4); rmax = 2.0, ngrid = 60)

exact(U; n = 201) = trapped_pair_transfer(τ -> PathIntegralMonteCarlo.prepare_interaction(U, 1, τ, λ), β, M; n, X = 10.0, bosons = true)
const soft_ref, rods_ref = exact(soft), exact(rods)

# The reference needs to be exact only to well below the statistical errors of about 10⁻²:
# grids of 151 and 201 points agree to 10⁻⁵.
@testset "Reference converges in the grid" begin
    for (U, fine) in ((soft, soft_ref), (rods, rods_ref))
        coarse = exact(U; n = 151)
        @test coarse.energy ≈ fine.energy atol = 1.0e-4
        @test coarse.exchange ≈ fine.exchange atol = 1.0e-4
    end
end

# The steps of 2.5·10⁵ keep the energy and the exchange probability of the same particles without
# their pair interaction at 8 errors or more.
function trapped_run(U, build, seed; steps = 250_000)
    s = System(HarmonicTrap(1.0), U; N = 2, M, β, L = 16.0, λ, dim = 1, seed, initial_extent = 2.0)
    E, C = sample!(s, build(s), (ThermodynamicEnergy(s), PermutationCycles(s)); steps)
    return estimate(E), estimate(C)
end

@testset "Soft Gaussian pair in a trap, bosons, $name moves" for (name, build, seed) in (
        ("canonical", canonical_moves, 61), ("worm", worm_moves, 62),
        ("Displace-dominated", s -> (Displace(1.0; weight = 20), Reshape(5), Permute(5)), 64),
        ("Reshape-dominated", s -> (Displace(1.0), Reshape(5; weight = 20), Permute(5)), 65),
        ("Permute-dominated", s -> (Displace(1.0), Reshape(5), Permute(5; weight = 20)), 66),
    )
    ref = soft_ref
    E, C = trapped_run(soft, build, seed)
    @info "Soft Gaussian pair in a trap, $name moves" ref E C
    @test agrees(E, ref.energy)
    @test agrees(C, ref.exchange)
    # the repulsion suppresses the exchange of free bosons
    @test !agrees(C, exchange_probability(β, M, 1))
end

@testset "Hard rods in a trap, bosons: no exchange" begin
    ref = rods_ref
    @test ref.exchange < 1.0e-12
    E, C = trapped_run(rods, canonical_moves, 63)
    @info "Hard rods in a trap" ref E C
    @test agrees(E, ref.energy)
    @test C.mean == 0
end
