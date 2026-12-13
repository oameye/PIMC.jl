# Figure "Energy_trapped_boson_varying_T" of arXiv:2406.03959 (Ch. 5): the total energy of N = 2
# to 5 ideal bosons in the two-dimensional unit trap against the temperature, with the
# thermodynamic and the virial estimator and the difference of the two (the inset), at the time
# step τ = 0.01 (J = 1/(0.01 T) beads) of the thesis, against the exact finite-J energy of the
# primitive action (ideal-boson recursion over cycle lengths, `thesis_exact.jl`).
# Run: julia --project=examples examples/thesis_energy_trapped_bosons_temperature.jl [collect]
using PIMC
include("thesis_common.jl")
include("thesis_exact.jl")

const PARTICLES = (2, 3, 4, 5)
const TEMPERATURES = (0.01, 0.04, 0.1, 0.5, 1.0, 2.0, 5.0)
const TIME_STEP = 0.01
const THERMALISATION = 2 * 10^5
const STEPS = 10^7
const TASKS = [(; N, T) for N in PARTICLES for T in TEMPERATURES]
const HEADER = ["N", "T", "J", "thermodynamic", "thermodynamic_error", "virial", "virial_error", "difference", "difference_error", "exchange", "exact_finite_J", "exact_continuum"]

function run_task(k, (; N, T))
    β, J = 1 / T, round(Int, 1 / (TIME_STEP * T))
    s = System(HarmonicTrap(1.0); N, M = J, β, L = 100.0, dim = 2, λ = 0.5, seed = 2000 + k)
    moves = canonical_moves(s)
    E, V, C = ThermodynamicEnergy(s), VirialEnergy(s), PermutationCycles(s)
    thermalise!(s, moves; steps = THERMALISATION)
    measure!(s, moves, (E, V, C); steps = STEPS, every = 5)
    e, v = estimate(E), estimate(V)
    # the two estimators are measured on the same chain: their difference needs its own error, so
    # the errors are combined as if independent, which overstates it
    values = [N, T, J, e.mean, e.error, v.mean, v.error, e.mean - v.mean, hypot(e.error, v.error), estimate(C).mean, trapped_boson_energy(β, J, 2, N), trapped_boson_energy_continuum(β, 2, N)]
    return save_row("energy_trapped_bosons_temperature", k, HEADER, map(sig, values))
end

collect_only() || foreach(((k, t),) -> run_task(k, t), my_tasks(TASKS))
get(ENV, "SGE_TASK_ID", "undefined") == "undefined" && collect_rows("energy_trapped_bosons_temperature")
