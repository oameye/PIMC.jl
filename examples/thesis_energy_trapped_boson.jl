# Figures "Energy_trapped_boson" (Ch. 4) and "Energy_virial_trapped_boson" (Ch. 5) of
# arXiv:2406.03959: the total energy of one boson in a two-dimensional harmonic trap
# (ħω = 1) at T = 0.5, 1, 5, 10, 20 and J = 10 to 400 beads, with the thermodynamic and the
# virial estimator, against the exact finite-J energy of the primitive action and the exact
# continuum energy coth(β/2). The thesis took 10⁷ measurements; so do these.
# Run: julia --project=examples examples/thesis_energy_trapped_boson.jl [collect]
using PIMC
include("thesis_common.jl")
include("thesis_exact.jl")

const TEMPERATURES = (0.5, 1.0, 5.0, 10.0, 20.0)
const BEADS = (10, 50, 100, 200, 300, 400)
const THERMALISATION = 10^5
const STEPS = 2 * 10^7      # one measurement every 2 steps: 10⁷
const TASKS = [(; T, J) for T in TEMPERATURES for J in BEADS]
const HEADER = ["T", "J", "thermodynamic", "thermodynamic_error", "virial", "virial_error", "exact_finite_J", "exact_continuum"]

function run_task(k, (; T, J))
    β = 1 / T
    s = System(HarmonicTrap(1.0); N = 1, M = J, β, L = 100.0, dim = 2, λ = 0.5, seed = 1000 + k)
    moves = canonical_moves(s)
    E, V = ThermodynamicEnergy(s), VirialEnergy(s)
    thermalise!(s, moves; steps = THERMALISATION)
    measure!(s, moves, (E, V); steps = STEPS, every = 2)
    e, v = estimate(E), estimate(V)
    return save_row("energy_trapped_boson", k, HEADER, map(sig, [T, J, e.mean, e.error, v.mean, v.error, trapped_boson_energy(β, J, 2, 1), coth(β / 2)]))
end

collect_only() || foreach(((k, t),) -> run_task(k, t), my_tasks(TASKS))
get(ENV, "SGE_TASK_ID", "undefined") == "undefined" && collect_rows("energy_trapped_boson")
