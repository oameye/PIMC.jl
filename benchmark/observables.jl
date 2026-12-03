using BenchmarkTools: BenchmarkGroup, @benchmarkable
using PIMC: observe!

# Observables / <observable> / <workload>: one sample of a thermalised closed configuration
# (the G-sector estimators also sample open worms; this times their closed sample). The winding superfluid fraction with its
# local profile is a scenario of its own, next to the global one.
scenario(o) = string(nameof(typeof(o)))
scenario(o::WindingSuperfluidFraction) =
    hasmethod(distribution, Tuple{typeof(o)}) ? "WindingSuperfluidFraction, local profile" : "WindingSuperfluidFraction"

function benchmark_observables!(SUITE::BenchmarkGroup)
    for (name, build) in pairs(WORKLOADS)
        s, moves, observables = thermalised(build)
        to_sector!(s, moves, Sector.Z)
        for o in observables
            SUITE["Observables"][scenario(o)][string(name)] =
                @benchmarkable observe!($o, $s) setup = to_sector!($s, $moves, Sector.Z) seconds = 1
        end
    end
    return SUITE
end
