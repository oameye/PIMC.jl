using BenchmarkTools: BenchmarkGroup, @benchmarkable
using PIMC: observe!

# Observables / <observable> / <workload>: one sample of a thermalised closed configuration
# (the G-sector estimators also sample open worms; this times their closed sample).
function benchmark_observables!(SUITE::BenchmarkGroup)
    for (name, build) in pairs(WORKLOADS)
        s, moves, observables = thermalised(build)
        to_sector!(s, moves, Sector.Z)
        for o in observables
            SUITE["Observables"][string(nameof(typeof(o)))][string(name)] =
                @benchmarkable observe!($o, $s) setup = to_sector!($s, $moves, Sector.Z) seconds = 1
        end
    end
    return SUITE
end
