# Two hard spheres in a three-dimensional trap, with the pair action squared and tabulated
# (`PairPotentialInteraction`), against the exact finite-M result of the sampled weight: the
# partial-wave transfer matrix of the relative coordinate with the same tabulated action
# (`trapped_pair_transfer_3d` in test/helpers/pair_potentials.jl). The reference takes the
# energy as a difference of ln Z over tables prepared at τ ± ϵ, so the sampled
# `ThermodynamicEnergy` also checks the three-dimensional derivative table. Distinguishable
# particles are sampled without `Permute`, with `Displace` or `Reshape` dominating; bosons
# with the canonical set, with `Permute` dominating, and with the worm moves, whose closed
# configurations carry the same weight.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))
include(joinpath(@__DIR__, "..", "helpers", "pair_potentials.jl"))

const β, M, λ, a = 1.0, 8, 0.5, 0.5
const spheres = PairPotentialInteraction(HardCorePotential(a); rmax = 2.6, ngrid = 60, nangle = 24)

# Tables are built once per τ and shared by every reference.
const tables = Dict{Float64, PathIntegralMonteCarlo.PairPotentialPropagator}()
prepared(τ) = get!(() -> PathIntegralMonteCarlo.prepare_interaction(spheres, 3, τ, λ), tables, τ)
exact(; n = 80, ny = 60, lmax = 14) = trapped_pair_transfer_3d(prepared, β, M; a, R = 8.0, n, ny, lmax)
const ref = exact()

# The reference needs to be exact only to well below the statistical errors of about 10⁻²:
# 1.5 times the radii, twice the angle nodes or partial waves up to l = 20 change it by
# less than 10⁻⁴.
@testset "Reference converges" begin
    for finer in (exact(; n = 120), exact(; ny = 120), exact(; lmax = 20))
        @test finer.distinguishable ≈ ref.distinguishable atol = 3.0e-4
        @test finer.bosons ≈ ref.bosons atol = 3.0e-4
        @test finer.exchange ≈ ref.exchange atol = 1.0e-5
    end
end

# The Reshape-dominated, canonical and worm runs keep the energy of the same spheres without
# their pair action at 8 errors or more; the Displace- and Permute-dominated runs lie 4 and 6
# errors from it at 10⁶ steps and keep them.
function trapped_run(build, seed, steps)
    s = System(HarmonicTrap(1.0), spheres; N = 2, M, β, L = 16.0, λ, dim = 3, seed, initial_extent = 3.0)
    E, C = sample!(s, build(s), (ThermodynamicEnergy(s), PermutationCycles(s)); steps)
    return estimate(E), estimate(C)
end

@testset "Hard spheres in a trap, distinguishable, $name moves" for (name, build, seed, steps) in (
        ("Displace-dominated", s -> (Displace(1.0; weight = 20), Reshape(4)), 71, 1_000_000),
        ("Reshape-dominated", s -> (Displace(1.0), Reshape(4; weight = 20)), 72, 500_000),
    )
    E, C = trapped_run(build, seed, steps)
    @info "Hard spheres in a trap, distinguishable, $name moves" ref E
    @test agrees(E, ref.distinguishable)
    @test C.mean == 0
end

@testset "Hard spheres in a trap, bosons, $name moves" for (name, build, seed, steps) in (
        ("canonical", canonical_moves, 73, 500_000),
        ("Permute-dominated", s -> (Displace(1.0), Reshape(4), Permute(4; weight = 20)), 74, 1_000_000),
        ("worm", worm_moves, 75, 700_000),
    )
    E, C = trapped_run(build, seed, steps)
    @info "Hard spheres in a trap, bosons, $name moves" ref E C
    @test agrees(E, ref.bosons)
    @test agrees(C, ref.exchange)
end
