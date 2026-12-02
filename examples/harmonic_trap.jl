# Bosons in a two-dimensional harmonic trap with a harmonic pair interaction: energy from
# the thermodynamic and virial estimators, pair distance and exchange statistics.
# Run: julia --project=examples examples/harmonic_trap.jl
using PIMC

function main(; N = 4, M = 16, β = 2.0, κ = 0.5, seed = 1)
    s = System(HarmonicTrap(1.0), HarmonicPair(κ); N, M, β, L = 10.0, seed, initial_extent = 2.0)
    moves = (Displace(1.0), Reshape(6), Permute(6))
    energy, virial = ThermodynamicEnergy(s), VirialEnergy(s)
    pairs, cycles = PairDistance(s; rmax = 5.0), PermutationCycles(s)

    thermalise!(s, moves; steps = 100_000)
    measure!(s, moves, (energy, virial, pairs, cycles); steps = 2_000_000, every = 20)

    E, δE = estimate(energy)
    Ev, δEv = estimate(virial)
    r2, δr2 = estimate(pairs)
    x, δx = estimate(cycles)
    println("N = $N, M = $M, β = $β, κ = $κ")
    println("  thermodynamic energy  $E ± $δE")
    println("  virial energy         $Ev ± $δEv")
    println("  ⟨r²⟩ per pair         $r2 ± $δr2")
    println("  exchange fraction     $x ± $δx")
    println("  cycle lengths         ", last(distribution(cycles)))
    println("  acceptance            ", map(acceptance_ratio, moves))
    return nothing
end

main()
