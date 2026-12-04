# Benchmark suite in the AirspeedVelocity/PkgBenchmark format: defines `SUITE`, grouped as
# category / scenario / parameter. One file per category, each adding its group through a
# `benchmark_<category>!` function. Workloads come from the shared corpus in workloads/.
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
include("efficiency.jl")
include("chains.jl")

const SUITE = BenchmarkGroup()
benchmark_moves!(SUITE)
benchmark_sweeps!(SUITE)
benchmark_observables!(SUITE)
benchmark_scaling!(SUITE)
benchmark_kernels!(SUITE)
benchmark_setup!(SUITE)
benchmark_efficiency!(SUITE)
benchmark_chains!(SUITE)
