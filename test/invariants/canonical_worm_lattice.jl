# Two samplers of one distribution. Bosons with a contact interaction in an optical lattice
# have no exact reference, but the canonical moves (permutations by Permute) and the worm
# moves (permutations by Swap in the G sector) must give the same energy, density, pair
# distances and exchange. The square lattice of lattice_angles(1) has period 1, so a box of
# integer side holds whole unit cells; at this depth and temperature the thermal wavelength
# √(2λβ) is close to the distance 1/√2 between neighbouring wells, and four in ten
# particles take part in exchange.
using PathIntegralMonteCarlo, Test
using PathIntegralMonteCarlo: prepare_interaction
include(joinpath(@__DIR__, "..", "helpers", "replicas.jl"))

const N, M, β, L, λ = 4, 16, 2.0, 2.0, 1 / π^2
const lattice = OpticalLattice(-4.0, lattice_angles(1))
const contact = prepare_interaction(ContactInteraction(2.0; rmax = 0.9, ngrid = 60), 2, β / M, λ)

# Energy, exchange fraction, mean square pair distance, the density on a grid of 4 × 4 cells
# per unit cell folded onto one cell, and the pair-distance histogram.
function observables(moves, seed; steps = 150_000)
    s = System(lattice, contact; N, M, β, L, λ, seed)
    set = moves(s)
    E, C, G, D = ThermodynamicEnergy(s), PermutationCycles(s), PairDistance(s; nbins = 10), Density(s; nbins = 8)
    thermalise!(s, set; steps = 40_000)
    measure!(s, set, (E, C, G, D); steps, every = 10)
    axis, n = distribution(D)
    n = reshape(n, 8, 8)
    cell = [sum(n[i + a, j + b] for a in (0, 4), b in (0, 4)) / 4 for i in 1:4, j in 1:4]
    return vcat(estimate(E).mean, estimate(C).mean, estimate(G).mean, vec(cell), distribution(G).mean)
end

@testset "Canonical and worm moves agree for contact-interacting bosons in a lattice" begin
    canonical = replicas(seed -> observables(canonical_moves, seed), 1:16)
    worm = replicas(seed -> observables(worm_moves, seed), 101:116)
    (μc, σc), (μw, σw) = replica_estimates(canonical), replica_estimates(worm)
    deviation = abs.(μc .- μw) ./ sqrt.(σc .^ 2 .+ σw .^ 2)
    names = (:energy, :exchange, :pair_r2)
    @info "canonical against worm in the lattice" canonical = NamedTuple{names}(Tuple(zip(μc[1:3], σc[1:3]))) worm = NamedTuple{names}(Tuple(zip(μw[1:3], σw[1:3]))) scalars = Tuple(deviation[1:3]) density = maximum(deviation[4:19]) pair_histogram = maximum(deviation[20:end])
    # five standard errors for a family of 29 comparisons over 16 replicas a side (see `vanishes`)
    @test all(<(5), deviation)
    # the comparison is not empty: the lattice modulates the density and the bosons exchange
    @test maximum(μc[4:19]) > 1.5 * minimum(μc[4:19])
    @test μc[2] > 0.05
end
