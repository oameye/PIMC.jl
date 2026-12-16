# A complete simulation compiled with `juliac --trim=safe`. Two bosons in a 2D
# harmonic trap at β = 1 with M = 10 beads; the program prints the thermodynamic and
# virial energies and exits with status 1 unless both lie within 4σ of the exact
# finite-M value of the primitive action.
# Build and run: make trim-exe
using PathIntegralMonteCarlo

const EXACT = 4.024946382350162   # test/helpers/references.jl: exact_energy_2bosons(1.0, 10, 2)

function simulate(seed::Int)
    s = System(HarmonicTrap(1.0); N = 2, M = 10, β = 1.0, L = 16.0, seed, initial_extent = 2.0)
    moves = (Displace(1.0), Reshape(5), Permute(5))
    energy, virial = ThermodynamicEnergy(s), VirialEnergy(s)
    thermalise!(s, moves; steps = 20_000)
    measure!(s, moves, (energy, virial); steps = 300_000)
    return estimate(energy), estimate(virial)
end

function (@main)(args::Vector{String})::Cint
    seed = isempty(args) ? 7 : parse(Int, args[1])
    (E, δE), (Ev, δEv) = simulate(seed)
    println(Core.stdout, "thermodynamic energy ", E, " ± ", δE)
    println(Core.stdout, "virial energy        ", Ev, " ± ", δEv)
    println(Core.stdout, "exact                ", EXACT)
    ok = abs(E - EXACT) < 4δE && abs(Ev - EXACT) < 4δEv
    println(Core.stdout, ok ? "PASS" : "FAIL")
    return ok ? Cint(0) : Cint(1)
end
