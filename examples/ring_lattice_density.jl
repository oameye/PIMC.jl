# Density of contact-interacting bosons in the N = 25 superfluid ring lattice of
# arXiv:2406.03959 (Ch. 6): twenty atoms at β = 5 in an attractive optical potential of
# depth V₀, in units where the lattice wave number is 2π and λ = ħ²/2m = 1/π².
# Run: julia --project=examples examples/ring_lattice_density.jl
using PIMC
using Plots: heatmap, savefig

function main(;
        V₀ = 6.0, g = 2.0, N = 20, M = 200, β = 5.0, L = 8.0, λ = 1 / π^2, seed = 1,
        thermalisation = 200_000, steps = 1_000_000
    )
    U = ContactInteraction2D(g; rmax = 1.0, ngrid = 200)
    s = System(OpticalLattice(-V₀, IntegerLattice.N25), U; N, M, β, L, λ, seed)
    moves = (Displace(0.5), Reshape(10), Permute(20))
    d, cycles = Density(s; nbins = 160), PermutationCycles(s)

    thermalise!(s, moves; steps = thermalisation)
    measure!(s, moves, (d, cycles); steps = steps, every = 50)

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
