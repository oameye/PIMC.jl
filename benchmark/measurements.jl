using BenchmarkTools: BenchmarkGroup, @benchmarkable
using PIMC: observe!

# Measurements / <estimator> / <workload>: one measurement of a thermalised closed
# configuration (measurements are taken in the Z sector only).
function benchmark_measurements!(SUITE::BenchmarkGroup)
    for (name, build) in pairs(WORKLOADS)
        s, moves, measurements = thermalised(build)
        to_sector!(s, moves, Sector.Z)
        for m in measurements
            SUITE["Measurements"][string(nameof(typeof(m)))][string(name)] =
                @benchmarkable observe!($m, $s) setup = to_sector!($s, $moves, Sector.Z) seconds = 1
        end
    end
    return SUITE
end
