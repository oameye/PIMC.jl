# The benchmark suite (docs/architecture/decisions/0061-one-benchmark-suite.md): the
# Efficiency systems, which run outside BenchmarkTools (efficiency.jl), and `SUITE`, one
# diagnostic benchmark per code path, grouped as category / scenario / parameter. One file per
# category, each adding its group through a `benchmark_<category>!` function. Benchmarks pick
# their systems from the shared corpus in workloads/ by name. Pull requests and the tracker
# run this suite through benchmark/run.jl, with the same settings.
# Local run and comparison with the previous run: make benchmark
using BenchmarkTools: BenchmarkGroup
using PathIntegralMonteCarlo

include(joinpath(@__DIR__, "..", "workloads", "workloads.jl"))
include("efficiency.jl")
include("moves.jl")
include("sweeps.jl")
include("replicas.jl")
include("observables.jl")
include("scaling.jl")
include("kernels.jl")
include("setup.jl")

# The workload after 2·10⁴ thermalisation steps, run on to a closed configuration with the
# particle number it was built with. A grand-canonical workload then starts at a fixed N
# rather than at whatever N its chain reached, so that a change of the random-draw order
# does not change the size of the system the diagnostic groups time.
function benchmark_start(build)
    s, moves, observables = build()
    N = nparticles(s)
    thermalise!(s, moves; steps = 20_000)
    to_sector!(s, moves, Sector.Z)
    for _ in 1:100_000
        nparticles(s) == N && return s, moves, observables
        measure!(s, moves, (); steps = 10)
        to_sector!(s, moves, Sector.Z)
    end
    return error("$(nameof(build)) did not return to N = $N")
end

# One start per workload that a diagnostic benchmark names, built once and shared by the
# groups, each of which times copies of it. The values are of many system types, so the
# dictionary holds them untyped; each benchmark interpolates its own concrete start.
const STARTS = Dict{Symbol, Any}(
    name => benchmark_start(getfield(WORKLOADS, name)) for name in union(
            (workload for (_, workload) in MOVE_CASES),
            (case.workload for case in OBSERVABLE_CASES),
            SWEEP_WORKLOADS,
        )
)

const SUITE = BenchmarkGroup()
benchmark_moves!(SUITE, STARTS)
benchmark_sweeps!(SUITE, STARTS)
benchmark_replicas!(SUITE, STARTS)
benchmark_observables!(SUITE, STARTS)
benchmark_scaling!(SUITE)
benchmark_kernels!(SUITE)
benchmark_setup!(SUITE)
