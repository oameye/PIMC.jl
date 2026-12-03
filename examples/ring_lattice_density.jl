# Density of contact-interacting bosons in the ring lattice of field norm 25 of
# arXiv:2406.03959 (Ch. 5): N = 20 atoms, M = 200 beads, β = 5, attractive optical potential of
# depth V₀ (4, 6 or 10 in the thesis) and contact coupling g (2 or 20), in units where the
# lattice wave number is 2π and λ = ħ²/2m = 1/π². The lattice repeats with period 5 along the
# axes, so the box is L = 10: four unit cells, 20 atoms. The thesis box L = 8 is not a multiple
# of the period and cuts the lattice with a seam, which `System` rejects.
# The default coupling g = 1 keeps a/√(2λτ) = 0.03 inside the validity range of the contact
# propagator; at g = 2 and M = 200 it is 0.61, and `ContactInteraction2D` rejects the table.
# Run: julia --project=examples examples/ring_lattice_density.jl
using PIMC
using Plots: heatmap, savefig

function main(;
        V₀ = 6.0, g = 1.0, N = 20, M = 200, β = 5.0, L = 10.0, λ = 1 / π^2, seed = 1,
        thermalisation = 200_000, steps = 1_000_000
    )
    U = ContactInteraction2D(g; rmax = 1.0, ngrid = 200)
    s = System(OpticalLattice(-V₀, integer_lattice(25)), U; N, M, β, L, λ, seed)
    moves = canonical_moves(s)
    d, cycles = Density(s; nbins = 100), PermutationCycles(s)

    thermalise!(s, moves; steps = thermalisation)
    measure!(s, moves, (d, cycles); steps, every = 50)

    x, n = distribution(d)
    println("exchange fraction ", estimate(cycles), ", acceptance ", map(acceptance_ratio, moves))
    savefig(
        heatmap(
            x, x, permutedims(reshape(n, length(x), length(x))); aspect_ratio = 1, xlabel = "x", ylabel = "y",
            title = "V₀ = $V₀, g = $g"
        ), "ring_lattice_density.png"
    )
    return nothing
end

main()
