# Shared workload corpus: benchmarks, JET/inference/allocation checks and the trim entry
# point all read these, so a new public feature gets a workload here. Public API only.
using PIMC
using Random: Random

harmonic(r) = 0.5 * sum(abs2, r)
square_lattice(r) = 8.0 * (cos(π * r[1])^2 + cos(π * r[2])^2) / 2

"""Named systems: the regression-test traps, and a lattice closer to the thesis runs."""
const WORKLOADS = (
    trap_N1_M10 = (; potential = harmonic, N = 1, M = 10, L = 100.0, T = 1.0),
    trap_N2_M10 = (; potential = harmonic, N = 2, M = 10, L = 100.0, T = 1.0),
    lattice_N16_M100 = (; potential = square_lattice, N = 16, M = 100, L = 4.0, T = 1.0),
)

build_system(w) = System(w.potential; dV = identity, dim = 2, λ = 0.5, M = w.M, N = w.N, L = w.L, T = w.T)

function default_moves(s, N)
    return N > 1 ?
        [(1, PolymerCenterOfMass(s, 1.0)), (1, ReshapeLinear(s, 5)), (1, ReshapeSwapLinear(s, 5))] :
        [(1, SingleCenterOfMass(s, 1.0)), (1, ReshapeLinear(s, 5))]
end

"""A seeded, thermalised system and its move set."""
function thermalised(w; seed = 1234, steps = 2_000)
    Random.seed!(seed)
    s = build_system(w)
    moves = default_moves(s, w.N)
    run!(s, steps, moves)
    return s, moves
end
