# Benchmark suite in the AirspeedVelocity/PkgBenchmark format: defines `SUITE`.
# Local run: make benchmark
using BenchmarkTools
using PIMC
include(joinpath(@__DIR__, "..", "workloads", "workloads.jl"))

const SUITE = BenchmarkGroup()

for (name, w) in pairs(WORKLOADS)
    g = SUITE[string(name)] = BenchmarkGroup()
    s, moves = thermalised(w)
    for (_, u) in moves
        g["move/" * string(nameof(typeof(u)))] = @benchmarkable $u($s)
    end
    g["sweep/1000_steps"] = @benchmarkable run!($s, 1_000, $moves)
    g["measure/Energy"] = @benchmarkable e($s) setup = (e = Energy($s, 2)) evals = 1
    g["measure/Density"] = @benchmarkable d($s) setup = (d = Density($s)) evals = 1
    g["construct/System"] = @benchmarkable build_system($w)
end
