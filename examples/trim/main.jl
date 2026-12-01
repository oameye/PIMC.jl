# Gate 6: a complete simulation compiled with `juliac --trim=safe`. Two bosons in a 2D
# harmonic trap at β = 1 with M = 10 beads; the program prints the thermodynamic and
# virial energies and exits with status 1 unless both lie within 4σ of the exact
# finite-M value of the primitive action.
# Build and run: make trim-exe
using PIMC

const EXACT = 4.024946382350162   # test/helpers/references.jl: exact_energy_2bosons(1.0, 10, 2)

function simulate(seed::Int)
    s = System(HarmonicTrap(1.0); N = 2, M = 10, β = 1.0, L = 8.0, seed, initial_extent = 2.0)
    moves = (CenterOfMass(1.0), Reshape(5), Swap(5))
    energy, virial = Energy(), VirialEnergy(s)
    thermalise!(s, moves, 20_000)
    run!(s, moves, 300_000, (energy, virial))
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
