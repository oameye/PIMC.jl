# Density and superfluid fraction of contact-interacting bosons in the ring lattices of field
# norm n = 25 and n = 65 of arXiv:2406.03959 (Ch. 5), in units where the lattice wave number
# is 2π, λ = ħ²/2m = 1/π² and the recoil energy is one. The scripts `thesis_densityl25.jl`
# and `thesis_densityl65.jl` call `thesis_figure` for the two figures of the thesis.
#
# Sites (peaks of the intensity, the "interstitial peaks" of the thesis) lie at (aP, bP) and
# ((a + ½)P, (b + ½)P) with P = √n the period; between them, at (P/2, 0) and (0, P/2), lie
# holes of zero intensity, each ringed by secondary maxima at distance 1.2 (the "rings").
#
# Thesis runs: N = 20, β = 5 (T = 0.2; the text quotes the time step τ = 0.025 as the
# temperature), M = 200, in square boxes of side 16 (n = 25) and 20 (n = 65), whose half side
# the old code called L. Neither box is a whole number of periods. Here the boxes are the
# commensurate ones of the same density: side 20 = 4P with N = 31 for n = 25 (0.0775 against
# 0.078) and side 2P with N = 13 for n = 65 (0.05). The coupling g = 2 has the scattering
# length a = exp(-2π/g) = 0.043, and the contact propagator is valid for a/√(2λτ) below 0.37:
# τ = 0.125 (M = 40) with the fourth-order Takahashi-Imada action instead of M = 200.
# The thesis coupling g = 20 (a = 0.73) lies outside the zero-range validity range at every
# τ, and `ContactInteraction` rejects it. The moves are the worm set: at V₀ = 10 the canonical
# moves leave atoms on the rings for longer than 10⁸ steps, and their chains disagree with each
# other and with the worm chains, which agree with canonical chains at V₀ = 4 and 6.
using PathIntegralMonteCarlo
using Plots: heatmap, plot, savefig

"""Box side and particle number of the commensurate box at the thesis density, per norm."""
const BOXES = Dict(25 => (L = 20.0, N = 31), 65 => (L = 2 * sqrt(65), N = 13))

"""Lattice depths of the thesis, top to bottom of its figures, and the coupling."""
const DEPTHS = (10.0, 6.0, 4.0)
const COUPLING = 2.0

"""
One chain of the ring lattice of norm `n`: the density histogram, the global winding
superfluid fraction, the exchange fraction and the energy. `moves` builds the move set from
the system: `worm_moves`, or `canonical_moves` as in the thesis, which mix too slowly at V₀ = 10.
"""
function ring_lattice(
        n; V₀, g = COUPLING, β = 5.0, M = 40, L = BOXES[n].L, N = BOXES[n].N, seed = 1,
        thermalisation = 100_000, steps = 500_000, every = 50, nbins = 200, moves = worm_moves
    )
    U = ContactInteraction(g; rmax = 1.0, ngrid = 200)
    s = System(OpticalLattice(-V₀, lattice_angles(n)), U; N, M, β, L, λ = 1 / π^2, seed, action = TakahashiImada())
    set = moves(s)
    obs = (
        density = Density(s; nbins), superfluid = WindingSuperfluidFraction(s),
        exchange = PermutationCycles(s), energy = ThermodynamicEnergy(s),
    )
    thermalise!(s, set; steps = thermalisation)
    measure!(s, set, obs; steps, every)
    x, ρ = distribution(obs.density)
    return (;
        x, ρ, superfluid = estimate(obs.superfluid), exchange = estimate(obs.exchange),
        energy = estimate(obs.energy), acceptance = map(acceptance_rate, set),
    )
end

# Distances from (x, y) to the nearest site and the nearest hole of the lattice of period P.
function site_and_hole_distance(x, y, P)
    u, v = mod(x, P), mod(y, P)
    site = min(hypot(min(u, P - u), min(v, P - v)), hypot(u - P / 2, v - P / 2))
    hole = min(hypot(u - P / 2, min(v, P - v)), hypot(min(u, P - u), v - P / 2))
    return site, hole
end

"""
Measures of a density map `ρ` on the bin centres `x` (both axes) of the lattice of norm `n`:
the share of the atoms on the sites (r < 0.4 from a site), on the rings (0.9 ≤ r < 1.5 from a
hole) and elsewhere, the area shares of these classes, and the azimuthal density profile
around the holes in steps of 0.1. From the profile: the density at the hole centre, at the
ring maximum and at the minimum between ring and sites (1.4 ≤ r < 1.8), and the leakage, the
ratio of that minimum to the ring maximum.
"""
function lattice_measures(n, x, ρ)
    P, Δ = sqrt(n), step(x)
    shares, area = zeros(3), zeros(3)
    profile, counts = zeros(25), zeros(Int, 25)
    k = 0
    for y in x, xx in x   # column-major, x fastest
        k += 1
        site, hole = site_and_hole_distance(xx, y, P)
        class = site < 0.4 ? 1 : 0.9 <= hole < 1.5 ? 2 : 3
        shares[class] += ρ[k] * Δ^2
        area[class] += Δ^2
        b = floor(Int, hole / 0.1) + 1
        b <= 25 && (profile[b] += ρ[k]; counts[b] += 1)
    end
    profile ./= max.(counts, 1)
    r = 0.05:0.1:2.45
    ring = maximum(profile[0.9 .<= r .< 1.5])
    gap = minimum(profile[1.4 .<= r .< 1.8])
    return (;
        sites = shares[1] / sum(shares), rings = shares[2] / sum(shares), elsewhere = shares[3] / sum(shares),
        area = area ./ sum(area), hole = profile[1], ring, gap, leakage = gap / ring,
    )
end

"""
The figure "densityl`n`" of the thesis: one chain per depth (and per seed in `seeds`), the
seed-averaged density maps as heatmaps in `densityl<n>.png`, and a table of the superfluid
fraction, the exchange fraction and the lattice measures. Keywords go to `ring_lattice`.
"""
function thesis_figure(n; seeds = 1:1, kwargs...)
    panels = []
    println("n = $n, g = $COUPLING, box $(BOXES[n])")
    for V₀ in DEPTHS
        runs = [ring_lattice(n; V₀, seed, kwargs...) for seed in seeds]
        x, ρ = runs[1].x, sum(r -> r.ρ, runs) / length(runs)
        m = lattice_measures(n, x, ρ)
        sf = [r.superfluid.mean for r in runs]
        println(
            "V₀ = $V₀: superfluid fraction ", round.(sf; sigdigits = 3), " (errors ",
            round.([r.superfluid.error for r in runs]; sigdigits = 2), "), exchange ",
            round.([r.exchange.mean for r in runs]; sigdigits = 3),
            ", sites/rings/elsewhere ", round.((m.sites, m.rings, m.elsewhere); digits = 3),
            ", leakage ", round(m.leakage; digits = 3)
        )
        nb = length(x)
        push!(panels, heatmap(x, x, permutedims(reshape(ρ, nb, nb)); aspect_ratio = 1, title = "V₀ = $V₀, g = $COUPLING", colorbar = false))
    end
    savefig(plot(panels...; layout = (length(DEPTHS), 1), size = (400, 1200)), "densityl$n.png")
    return nothing
end
