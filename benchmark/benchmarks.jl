# Benchmark suite in the AirspeedVelocity/PkgBenchmark format: defines `SUITE`.
# Local run: make benchmark
using BenchmarkTools
using PIMC
using PIMC: measure!
include(joinpath(@__DIR__, "..", "workloads", "workloads.jl"))

const SUITE = BenchmarkGroup()

for (name, build) in pairs(WORKLOADS)
    g = SUITE[string(name)] = BenchmarkGroup()
    s, moves, measurements = thermalised(build)
    for (i, move) in enumerate(moves)
        # 1000 attempts of move i alone, started in the sector where it acts
        weights = ntuple(k -> k == i ? 1.0 : 0.0, length(moves))
        home = home_sector(move)
        g["move/" * string(nameof(typeof(move)))] = @benchmarkable run!($s, $moves, 1_000, (); weights = $weights) setup = to_sector!($s, $moves, $home)
    end
    g["sweep/1000_steps"] = @benchmarkable run!($s, $moves, 1_000, ())
    for m in measurements
        # measurements are taken in the Z sector only
        g["measure/" * string(nameof(typeof(m)))] = @benchmarkable measure!($m, $s) setup = to_sector!($s, $moves, Sector.Z)
    end
    g["construct/System"] = @benchmarkable $build()
end
