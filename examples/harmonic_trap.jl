# Bosons in a two-dimensional harmonic trap with a harmonic pair interaction: energy from
# the thermodynamic and virial estimators, pair distance and exchange statistics.
# Run: julia --project=examples examples/harmonic_trap.jl
using PathIntegralMonteCarlo

function main(; N = 4, β = 2.0, τ = 0.125, κ = 0.5, seed = 1)
    s = System(HarmonicTrap(1.0), HarmonicInteraction(κ); N, β, τ, L = 20.0, seed)
    moves = canonical_moves(s)
    obs = (
        E = ThermodynamicEnergy(s), Ev = VirialEnergy(s),
        r = PairDistance(s; rmax = 5.0), cycles = PermutationCycles(s),
    )

    thermalise!(s, moves; steps = 100_000)
    measure!(s, moves, obs; steps = 2_000_000, every = 20)

    E, Ev, r2, x = map(estimate, obs)
    println("N = $N, β = $β, τ = $τ, κ = $κ")
    println("  thermodynamic energy  $(E.mean) ± $(E.error)")
    println("  virial energy         $(Ev.mean) ± $(Ev.error)")
    println("  ⟨r²⟩ per pair         $(r2.mean) ± $(r2.error)")
    println("  exchange fraction     $(x.mean) ± $(x.error)")
    println("  cycle lengths         ", distribution(obs.cycles).mean)
    println("  acceptance            ", map(acceptance_rate, moves))
    return nothing
end

main()
