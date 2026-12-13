# Density and superfluid fraction of interacting bosons in the ring lattices of field norm
# n = 25 and n = 65 of arXiv:2406.03959 (Ch. 5), in units where the lattice wave number is
# 2π, λ = ħ²/2m = 1/π² and the recoil energy is one. The scripts `thesis_densityl25.jl` and
# `thesis_densityl65.jl` run the figures of the thesis with it.
#
# Sites (peaks of the intensity, the "interstitial peaks" of the thesis) lie at (aP, bP) and
# ((a + ½)P, (b + ½)P) with P = √n the period; between them, at (P/2, 0) and (0, P/2), lie
# holes of zero intensity, each ringed by secondary maxima at distance 1.2 (the "rings").
#
# Thesis runs: N = 20, β = 5 (T = 0.2; the text quotes the time step τ = 0.025 as the
# temperature), M = 200, in square boxes of side 16 (n = 25) and 20 (n = 65), whose half side
# the old code called L. Neither box is a whole number of periods. Here the boxes are the
# commensurate ones of the same density: side 20 = 4P with N = 31 for n = 25 (0.0775 against
# 0.078) and side 2P with N = 13 for n = 65 (0.05).
#
# The coupling g̃ has the two-dimensional scattering length a = exp(-2π/g̃) (the `g0` of
# `ContactInteraction`, ln(η k a) = 2π/g̃ + ... with η = e^γ/2 of the thesis, Sec. 5.1.2).
# At g̃ = 2, a = 0.043, the zero-range propagator is valid for a/√(2λτ) below 0.37 and is
# used at τ = 0.125 (M = 40) with the fourth-order Takahashi-Imada action instead of M = 200.
# At g̃ = 20, a = 0.73 is comparable to the ring radius 1.2 and `ContactInteraction` rejects
# it at every τ. A two-dimensional hard disk of diameter a has the same scattering length
# and a positive pair propagator at every τ: `PairPotentialInteraction(HardCorePotential(a))`
# replaces the contact interaction there. At g̃ = 2 both models are run as a cross-check.
using PIMC

"""Box side and particle number of the commensurate box at the thesis density, per norm."""
const BOXES = Dict(25 => (L = 20.0, N = 31), 65 => (L = 2 * sqrt(65), N = 13))

"""Lattice depths of the thesis, top to bottom of its figures."""
const DEPTHS = (10.0, 6.0, 4.0)

"""Two-dimensional scattering length of the coupling `g̃`."""
scattering_length(g) = exp(-2π / g)

"""
The pair interaction of coupling `g` for a system of time step `τ` and kinetic scale `λ`: the
zero-range `ContactInteraction`, or with `hard_core` the hard disk of the same scattering
length with its table cut at a + 7√(2λτ), where it holds the excluded volume of a link to 10⁻⁴.
"""
function pair_interaction(g, τ, λ; hard_core)
    a = scattering_length(g)
    hard_core || return ContactInteraction(g; rmax = 1.0, ngrid = 200)
    return PairPotentialInteraction(HardCorePotential(a); rmax = a + 7 * sqrt(2 * λ * τ))
end

"""
One chain of the ring lattice of norm `n`: the density histogram, the local and the global
winding superfluid fraction, the exchange fraction and the energy. `moves` builds the move set
from the system: `worm_moves`, or `canonical_moves` as in the thesis, which mix too slowly at
V₀ = 10.
"""
function ring_lattice(
        n; V₀, g, hard_core, β = 5.0, M = 40, L = BOXES[n].L, N = BOXES[n].N, seed = 1,
        thermalisation = 100_000, steps = 500_000, every = 50, nbins = 200, moves = worm_moves
    )
    λ = 1 / π^2
    U = pair_interaction(g, β / M, λ; hard_core)
    s = System(OpticalLattice(-V₀, lattice_angles(n)), U; N, M, β, L, λ, seed, action = TakahashiImada())
    set = moves(s)
    obs = (
        density = Density(s; nbins), superfluid = WindingSuperfluidFraction(s, Cells(nbins)),
        exchange = PermutationCycles(s), energy = ThermodynamicEnergy(s),
    )
    thermalise!(s, set; steps = thermalisation)
    measure!(s, set, obs; steps, every)
    x, ρ = distribution(obs.density)
    return (;
        x, ρ, local_superfluid = distribution(obs.superfluid).mean, superfluid = estimate(obs.superfluid),
        exchange = estimate(obs.exchange), energy = estimate(obs.energy), acceptance = map(acceptance_rate, set),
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
The class of every cell of the grid `x` × `x` (column-major, x fastest) of the lattice of norm
`n`, with the distance to the nearest hole: 1 on a site (r < 0.4 from a site, where the
intensity has fallen to zero), 2 on a ring (0.9 ≤ r < 1.5 from a hole), 3 elsewhere.
"""
function classify(n, x)
    P = sqrt(n)
    class, hole = Int[], Float64[]
    for y in x, xx in x
        site, h = site_and_hole_distance(xx, y, P)
        push!(class, site < 0.4 ? 1 : 0.9 <= h < 1.5 ? 2 : 3)
        push!(hole, h)
    end
    return class, hole
end

"""
Measures of a density map `ρ` on the bin centres `x` (both axes) of the lattice of norm `n`:
the share of the atoms on the sites, on the rings and elsewhere (`classify`), the area shares
of these classes, and the azimuthal density profile around the holes in steps of 0.1. From
the profile: the density at the hole centre, at the ring maximum and at the minimum between
ring and sites (1.4 ≤ r < 1.8), and the leakage, the ratio of that minimum to the ring maximum.
"""
function lattice_measures(n, x, ρ)
    Δ = step(x)
    class, hole = classify(n, x)
    shares = [sum(ρ[class .== c]) * Δ^2 for c in 1:3]
    area = [count(==(c), class) * Δ^2 for c in 1:3]
    profile, counts = zeros(25), zeros(Int, 25)
    for (k, h) in enumerate(hole)
        b = floor(Int, h / 0.1) + 1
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

"""Density-weighted mean of the local fraction `f` over the cells of each class: ρ_s/ρ of the sites, the rings and elsewhere."""
function class_superfluid(n, x, ρ, f)
    class, _ = classify(n, x)
    return [sum(ρ[class .== c] .* f[class .== c]) / max(sum(ρ[class .== c]), eps()) for c in 1:3]
end

"""Average the square grid `ρ` (column-major, `nbins` per side) over blocks of 2 × 2 cells, weighted by `w`."""
function coarsen(ρ, nbins, w = ones(length(ρ)))
    A, W = reshape(ρ .* w, nbins, nbins), reshape(w, nbins, nbins)
    h = nbins ÷ 2
    block(B) = [sum(B[(2i - 1):(2i), (2j - 1):(2j)]) for i in 1:h, j in 1:h]
    return vec(block(A) ./ max.(block(W), eps()))
end
