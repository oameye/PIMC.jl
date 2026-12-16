# Tables "boson energy worms" and "two boson energy worms" of arXiv:2406.03959 (Ch. 5): the
# worm benchmark of the thesis, the two-dimensional trap at T = 1 with 100 beads and both
# energy estimators. In the thesis the energy was biased once Advance/Recede joined
# Open/Close. Here the same move sets are compared with the exact finite-M energies
# (docs/derivations.md §12.4). Without Swap two particles stay distinguishable and the
# reference is twice the one-particle energy, the 4.328 of the thesis table; with Swap the
# particles are bosons and the energy is lower.
# Run: julia --project=examples examples/thesis_worm_energies.jl
using PathIntegralMonteCarlo

const β, M, d = 1.0, 100, 2
const τ = β / M

# Ring-polymer modes of the unit trap with λ = 1/2, closed onto themselves (periodic) or, for
# the relative coordinate of an exchanged pair, onto its reflection (antiperiodic).
periodic = [2π * k / M for k in 0:(M - 1)]
antiperiodic = [(2k + 1) * π / M for k in 0:(M - 1)]
mode_lnz(θs) = -0.5 * sum(log(2 - 2cos(θ) + τ^2) for θ in θs)
mode_energy(θs) = (τ / M) * sum(1 / (2 - 2cos(θ) + τ^2) for θ in θs)

one = d * mode_energy(periodic)
exchange = 1 / (1 + exp(d * (mode_lnz(periodic) - mode_lnz(antiperiodic))))
bosons = one + (1 - exchange) * one + exchange * d * mode_energy(antiperiodic)

open_advance(s) = (Displace(1.0), Reshape(25; weight = 4), OpenClose(M - 1), AdvanceRecede(25))
open_advance_swap(s) = (open_advance(s)..., Swap(25))

for (N, name, build, exact, seed) in (
        (1, "Open/Close and Advance/Recede", open_advance, one, 71),
        (2, "Open/Close and Advance/Recede", open_advance, 2one, 72),
        (2, "with Swap", open_advance_swap, bosons, 73),
        (2, "default worm moves", worm_moves, bosons, 74),
    )
    s = System(HarmonicTrap(1.0); N, M, β, L = 200.0, dim = d, λ = 0.5, seed, initial_extent = 2.0)
    moves = build(s)
    E, V = ThermodynamicEnergy(s), VirialEnergy(s)
    thermalise!(s, moves; steps = 50_000)
    measure!(s, moves, (E, V); steps = 2_000_000, every = 2)
    pull(o) = round((estimate(o).mean - exact) / estimate(o).error; digits = 2)
    println("N = $N, $name: exact $(round(exact; digits = 4)), thermodynamic $(estimate(E)) (pull $(pull(E))), virial $(estimate(V)) (pull $(pull(V)))")
end
