# Figure "log_Nz-Ng_plot_box" of arXiv:2406.03959 (Ch. 5): the ratio N_G/N_Z of the steps of
# the chain spent in the G and the Z sector is proportional to the weight of the G sector,
# N_G/N_Z = C Z_G/Z, and independent of everything else. Here the weight is the `sector_weight`
# w of `OpenClose`, held fixed (the tuning of thermalisation is not run), and the prefactor is
# known in closed form.
#
# (a) Open and close for one free boson in a periodic box of side 16 (d = 2, λ = 1/2), at
#     T = 0.5, 1, 5, 10 with J = 100 beads and worms of up to m̄ = 20 links. A worm opens at one
#     of the J beads with a gap of 1 to m̄ links, so with C = w (4πλm̄τ)^{-d/2}/(J m̄) the ratio
#     is w (J/m̄)^{d/2} = 5 w, independent of T (the thesis' C carries the factor of T).
# (b) Insert and remove in the grand-canonical ensemble at βμ = -6, in boxes of side
#     L = 1 to 4 (T = 1, J = 100, m̄ = 20, capacity 8): a worldline is inserted from the empty
#     system, so to leading order in e^{βμ}V/(4πλβ) the ratio is w e^{βμ} (4πλm̄τ)^{-d/2} L^d.
# The ratio of the run is the fraction of the `STEPS` steps that ended in the G sector, in 20
# blocks for its error. Fits of log(N_G/N_Z) against log w give the exponent, 1 if proportional.
# Run: julia --project=examples examples/thesis_sector_ratio.jl [collect]
using PIMC
include("thesis_common.jl")

const WEIGHTS = 10.0 .^ (-2:0.5:2)
const STEPS = 2 * 10^7
const BLOCKS = 20
const J, SLICES, D, λ = 100, 20, 2, 0.5
const MU_BETA = -6.0
const TASKS = vcat(
    [(; panel = "a", parameter = T, w) for T in (0.5, 1.0, 5.0, 10.0) for w in WEIGHTS],
    [(; panel = "b", parameter = Float64(L), w) for L in 1:4 for w in WEIGHTS],
)
const HEADER = ["panel", "parameter", "w", "ratio", "ratio_error", "predicted"]

function build(panel, parameter, w, seed)
    if panel == "a"
        s = System(NoPotential(); N = 1, M = J, β = 1 / parameter, L = 16.0, dim = D, λ, seed)
        moves = (Displace(1.0), Reshape(25), OpenClose(SLICES; sector_weight = w), AdvanceRecede(25))
        predicted = w * (J / SLICES)^(D / 2)
    else
        β = 1.0
        s = System(NoPotential(); N = 0, M = J, β, L = parameter, dim = D, λ, seed, ensemble = GrandCanonical(MU_BETA / β; capacity = 8))
        moves = (Displace(1.0), Reshape(25), OpenClose(SLICES; sector_weight = w), AdvanceRecede(25))
        predicted = w * exp(MU_BETA) * (4π * λ * SLICES * β / J)^(-D / 2) * parameter^D
    end
    return s, moves, predicted
end

function run_task(k, (; panel, parameter, w))
    s, moves, predicted = build(panel, parameter, w, 5000 + k)
    in_G = zeros(Int, BLOCKS)
    per_block = STEPS ÷ BLOCKS
    measure!(s, moves, (); steps = per_block)       # the first block lets the chain forget its start
    for b in 1:BLOCKS, _ in 1:(per_block ÷ 10)
        measure!(s, moves, (); steps = 10)
        in_G[b] += sector(s) == Sector.G
    end
    f = in_G ./ (per_block ÷ 10)
    ratios = f ./ (1 .- f)
    mean, error = seed_mean(ratios)
    return save_row("sector_ratio", k, HEADER, map(sig, [panel, parameter, w, mean, error, predicted]))
end

collect_only() || foreach(((k, t),) -> run_task(k, t), my_tasks(TASKS))
get(ENV, "SGE_TASK_ID", "undefined") == "undefined" && collect_rows("sector_ratio")
collect_only() && collect_rows("sector_ratio")
