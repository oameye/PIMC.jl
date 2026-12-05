# Benchmark suite in the AirspeedVelocity/PkgBenchmark format: defines `SUITE`, grouped as
# category / scenario / parameter. One file per category, each adding its group through a
# `benchmark_<category>!` function. Workloads come from the shared corpus in workloads/.
# Pull requests run this suite. The Efficiency group is added by run.jl, which the benchmark
# tracker and `make benchmark` run: it is two thirds of the suite's time, and a change of the
# statistical efficiency shows on main one merge later.
# Local run and comparison with earlier runs: make benchmark
using BenchmarkTools: BenchmarkGroup
using PIMC

include(joinpath(@__DIR__, "..", "workloads", "workloads.jl"))
include("moves.jl")
include("sweeps.jl")
include("observables.jl")
include("scaling.jl")
include("kernels.jl")
include("setup.jl")

# The workload after 2·10⁴ thermalisation steps, run on to a closed configuration with the
# particle number it was built with. A grand-canonical workload then starts at a fixed N
# rather than at whatever N its chain reached, so that a change of the random-draw order
# does not change the size of the system the Moves, Sweeps and Observables groups time.
# Built once per workload and shared by those groups, each of which times copies of it. The
# starts are a vector of name => start: a map over the named tuple of workloads would infer
# one tuple of 23 different system types at once, which takes gigabytes.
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

const SUITE = BenchmarkGroup()
const STARTS = [string(name) => benchmark_start(build) for (name, build) in pairs(WORKLOADS)]
benchmark_moves!(SUITE, STARTS)
benchmark_sweeps!(SUITE, STARTS)
benchmark_observables!(SUITE, STARTS)
benchmark_scaling!(SUITE)
benchmark_kernels!(SUITE)
benchmark_setup!(SUITE)
