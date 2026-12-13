# Figure "Nheatmap" of arXiv:2406.03959 (Ch. 5): the number of particles of a weakly interacting
# Bose gas in a periodic box in the grand-canonical ensemble of the worm algorithm. (a) N along
# the chain at μ = 3 for g̃ = 5, 10, 15; (b) the mean N against the chemical potential μ and the
# coupling g̃. The thesis does not state the box, the temperature or the bead count; these are
# chosen here: L = 10, T = 1, λ = 1/2, J = 50 beads, μ in the units of the kinetic energy
# ħ²/2m, and a worm capacity of 400 particles. The interaction is the two-dimensional hard disk
# of the scattering length a = exp(-2π/g̃) of the coupling (see `ring_lattice_density.jl`),
# which has a positive pair propagator at every g̃; the zero-range propagator of the thesis does
# not above g̃ ≈ 4. A mean N within three errors of the capacity is the capacity-limited ensemble.
# Run: julia --project=examples examples/thesis_particle_number.jl [collect]
using PIMC
include("thesis_common.jl")

const L, β, λ, J, CAPACITY = 10.0, 1.0, 0.5, 50, 400
const COUPLINGS = 2.0:1.0:16.0
const POTENTIALS = (2.0, 2.5, 3.0, 3.5, 4.0)
const TRACE_COUPLINGS = (5.0, 10.0, 15.0)
const TRACE_STEPS = 10^5
const TRACE_EVERY = 100
const THERMALISATION = 2 * 10^6
const STEPS = 10^7
const TASKS = vcat(
    [(; kind = "heatmap", g, μ) for g in COUPLINGS for μ in POTENTIALS],
    [(; kind = "trace", g, μ = 3.0) for g in TRACE_COUPLINGS],
)

function system(g, μ, seed)
    a = exp(-2π / g)
    U = PairPotentialInteraction(HardCorePotential(a); rmax = a + 7 * sqrt(2 * λ * β / J))
    return System(NoPotential(), U; N = 0, M = J, β, L, λ, seed, ensemble = GrandCanonical(μ; capacity = CAPACITY))
end

function run_task(k, (; kind, g, μ))
    s = system(g, μ, 7000 + k)
    moves = worm_moves(s)
    if kind == "trace"
        # N along the chain from the empty box; the sector weight tunes from the first steps
        trace = Int[]
        for _ in 1:(TRACE_STEPS ÷ TRACE_EVERY)
            thermalise!(s, moves; steps = TRACE_EVERY)
            push!(trace, nparticles(s))
        end
        mkpath(RUNS)
        open(joinpath(RUNS, "particle_number_trace_$k.csv"), "w") do io
            println(io, "g,step,N")
            foreach(i -> println(io, "$g,$(i * TRACE_EVERY),$(trace[i])"), eachindex(trace))
        end
        return nothing
    end
    N = ParticleNumber(s)
    thermalise!(s, moves; steps = THERMALISATION)
    measure!(s, moves, (N,); steps = STEPS, every = 10)
    n = estimate(N)
    return save_row("particle_number", k, ["g", "mu", "N", "N_error", "capacity"], map(sig, [g, μ, n.mean, n.error, CAPACITY]))
end

function collect_traces()
    files = sort(filter(f -> occursin(r"^particle_number_trace_\d+\.csv$", f), readdir(RUNS)); by = f -> parse(Int, match(r"_(\d+)\.csv", f).captures[1]))
    mkpath(DATA)
    open(joinpath(DATA, "particle_number_trace.csv"), "w") do io
        println(io, "g,step,N")
        for f in files
            foreach(l -> println(io, l), readlines(joinpath(RUNS, f))[2:end])
        end
    end
    return nothing
end

collect_only() || foreach(((k, t),) -> run_task(k, t), my_tasks(TASKS))
if collect_only() || get(ENV, "SGE_TASK_ID", "undefined") == "undefined"
    # the heat-map rows are the files with a number below the trace tasks
    collect_rows("particle_number")
    collect_traces()
end
