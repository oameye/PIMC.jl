# Bosons in a two-dimensional harmonic trap with a harmonic pair interaction: energy from
# the thermodynamic and virial estimators, pair distance and exchange statistics.
# Run: julia --project=examples examples/harmonic_trap.jl
# PIMC_EXAMPLE_FRACTION scales every step count (CI runs 0.01).
using PIMC

const FRACTION = parse(Float64, get(ENV, "PIMC_EXAMPLE_FRACTION", "1"))

function main(;
        N = 4, β = 2.0, τ = 0.125, κ = 0.5, seed = 1,
        thermalisation = round(Int, FRACTION * 100_000), steps = round(Int, FRACTION * 2_000_000)
    )
    s = System(HarmonicTrap(1.0), HarmonicPair(κ); N, β, τ, L = 20.0, seed)
    moves = canonical_moves(s)
    obs = (
        E = ThermodynamicEnergy(s), Ev = VirialEnergy(s),
        r = PairDistance(s; rmax = 5.0), cycles = PermutationCycles(s),
    )

    thermalise!(s, moves; steps = thermalisation)
    measure!(s, moves, obs; steps, every = 20)

    E, Ev, r2, x = map(estimate, obs)
    println("N = $N, β = $β, τ = $τ, κ = $κ")
    println("  thermodynamic energy  $(E.mean) ± $(E.error)")
    println("  virial energy         $(Ev.mean) ± $(Ev.error)")
    println("  ⟨r²⟩ per pair         $(r2.mean) ± $(r2.error)")
    println("  exchange fraction     $(x.mean) ± $(x.error)")
    println("  cycle lengths         ", last(distribution(obs.cycles)))
    println("  acceptance            ", map(acceptance_ratio, moves))
    return nothing
end

main()
