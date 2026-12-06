# The two ring-lattice figures of the thesis ("densityl25", "densityl65"), all six panels of
# each at both couplings g̃ = 2 and 20, with the convergence in the bead count, the cross-check
# of the two interaction models and the local superfluid fraction. The tasks are the chains
# (case, depth, seed) of `CASES`; `ring_lattice_figure(n)` runs them (or the one `SGE_TASK_ID`
# selects), and with the argument `collect` joins the chains into `thesis_data/densityl<n>_*`.
include("thesis_common.jl")
include("ring_lattice_density.jl")

# Steps per chain: 2·10⁶ thermalisation and 10⁸ measured at T = 0.2 (β = 5, M = 40); a sample
# every 50 steps. The thesis took 10⁷ measurements; the cold chains (β = 40, M = 320, the same
# time step) take twice the steps.
const CASES = (
    (g = 2.0, hard_core = false, β = 5.0, M = 40, depths = DEPTHS, seeds = 1:4, thermalisation = 2 * 10^6, steps = 10^8),
    (g = 20.0, hard_core = true, β = 5.0, M = 40, depths = DEPTHS, seeds = 1:4, thermalisation = 2 * 10^6, steps = 10^8),
    (g = 20.0, hard_core = true, β = 5.0, M = 80, depths = DEPTHS, seeds = 1:4, thermalisation = 2 * 10^6, steps = 10^8),
    (g = 2.0, hard_core = true, β = 5.0, M = 40, depths = (6.0,), seeds = 1:2, thermalisation = 2 * 10^6, steps = 10^8),
)
const COLD_CASES = (
    (g = 2.0, hard_core = false, β = 40.0, M = 320, depths = (6.0, 4.0), seeds = 1:4, thermalisation = 4 * 10^6, steps = 2 * 10^8),
    (g = 20.0, hard_core = true, β = 40.0, M = 320, depths = (6.0, 4.0), seeds = 1:4, thermalisation = 4 * 10^6, steps = 2 * 10^8),
)

cases(n) = n == 65 ? (CASES..., COLD_CASES...) : CASES
tasks(n) = [(; c.g, c.hard_core, c.β, c.M, c.thermalisation, c.steps, V₀, seed) for c in cases(n) for V₀ in c.depths for seed in c.seeds]

const HEADER = [
    "g", "hard_core", "beta", "M", "V0", "seed", "steps", "sites", "rings", "elsewhere", "hole", "ring", "gap", "leakage",
    "exchange", "energy_per_atom", "energy_per_atom_error", "energy_samples", "superfluid", "superfluid_error", "sf_sites", "sf_rings", "sf_elsewhere", "wall",
]

function run_task(n, k, t)
    wall = @elapsed r = ring_lattice(n; V₀ = t.V₀, g = t.g, hard_core = t.hard_core, β = t.β, M = t.M, seed = t.seed, thermalisation = t.thermalisation, steps = t.steps)
    m = lattice_measures(n, r.x, r.ρ)
    sf = class_superfluid(n, r.x, r.ρ, r.local_superfluid)
    values = Any[
        t.g, t.hard_core, t.β, t.M, t.V₀, t.seed, t.steps, m.sites, m.rings, m.elsewhere, m.hole, m.ring, m.gap, m.leakage,
        r.exchange.mean, r.energy.mean / BOXES[n].N, r.energy.error / BOXES[n].N, r.energy.effective_samples, r.superfluid.mean, r.superfluid.error, sf..., wall,
    ]
    save_row("densityl$(n)", k, HEADER, map(sig, values))
    ρ = coarsen(r.ρ, length(r.x))
    mkpath(RUNS)
    writedlm(joinpath(RUNS, "densityl$(n)_$(k)_rho.csv"), sig.(ρ; digits = 4), ',')
    writedlm(joinpath(RUNS, "densityl$(n)_$(k)_sf.csv"), sig.(coarsen(r.local_superfluid, length(r.x), r.ρ); digits = 4), ',')
    return nothing
end

# Upper bound (95 %) on ρ_s/ρ when no winding was sampled: at most 3 winding samples in the
# effective number of independent samples of the energy, ρ_s/ρ < L²(3/n_eff)/(2dλβN).
function superfluid_bound(n, β, samples)
    L, N = BOXES[n]
    return L^2 * (3 / samples) / (2 * 2 * (1 / π^2) * β * N)
end

parse_field(x) = x == "true" ? true : x == "false" ? false : parse(Float64, x)

"""
Join the chains of the figure of norm `n` into `thesis_data/densityl<n>.csv` (every chain),
`densityl<n>_summary.csv` (mean and seed-to-seed standard error per case) and the seed-averaged
maps of density and local superfluid fraction in `densityl<n>_maps/`.
"""
function collect_figure(n)
    header, rows, indices = collect_rows("densityl$n")
    chains = [NamedTuple{Tuple(Symbol.(header))}(Tuple(parse_field.(r))) for r in rows]
    mkpath(joinpath(DATA, "densityl$(n)_maps"))
    casekey(c) = (c.g, c.hard_core, c.beta, c.M, c.V0)
    measures = [:sites, :rings, :elsewhere, :hole, :ring, :gap, :leakage, :exchange, :energy_per_atom, :superfluid, :sf_sites, :sf_rings, :sf_elsewhere, :wall]
    open(joinpath(DATA, "densityl$(n)_summary.csv"), "w") do io
        println(io, "g,hard_core,beta,M,V0,seeds,", join(vcat([[string(x), "$(x)_error"] for x in measures]...), ","), ",energy_per_atom_binned_error,superfluid_binned_error,superfluid_bound")
        for key in unique(casekey.(chains))
            members = findall(c -> casekey(c) == key, chains)
            cells = Any[key..., length(members)]
            for m in measures
                mean, error = seed_mean([getproperty(chains[i], m) for i in members])
                push!(cells, sig(mean), sig(error))
            end
            binned(f) = sqrt(sum(abs2, [getproperty(chains[i], f) for i in members])) / length(members)   # rms binned error of the mean over seeds
            push!(cells, sig(binned(:energy_per_atom_error)), sig(binned(:superfluid_error)))
            winding = [chains[i].superfluid for i in members]
            samples = sum(chains[i].energy_samples for i in members)
            push!(cells, all(iszero, winding) ? sig(superfluid_bound(n, key[3], samples)) : "")
            println(io, join(cells, ","))
            tag = "g$(Int(key[1]))_$(key[2] ? "hard" : "contact")_beta$(Int(key[3]))_M$(Int(key[4]))_V$(Int(key[5]))"
            # maps of the cases the figures show: not the bead-count check or the model check, and the
            # local superfluid map only when some winding was sampled (it is zero otherwise)
            (key[4] == 80 || (key[1] == 2 && key[2])) && continue
            for kind in ("rho", "sf")
                maps = [readdlm(joinpath(RUNS, "densityl$(n)_$(indices[i])_$kind.csv"), ',') for i in members]
                map_mean = sum(maps) / length(maps)
                kind == "sf" && all(iszero, map_mean) && continue
                writedlm(joinpath(DATA, "densityl$(n)_maps", "$(tag)_$kind.csv"), sig.(map_mean; digits = 4), ',')
            end
        end
    end
    return nothing
end

"""Run the chains of the figure of norm `n` that this process owns, then collect them if it ran all of them."""
function ring_lattice_figure(n)
    collect_only() && return collect_figure(n)
    foreach(((k, t),) -> run_task(n, k, t), my_tasks(tasks(n)))
    get(ENV, "SGE_TASK_ID", "undefined") == "undefined" && collect_figure(n)
    return nothing
end
