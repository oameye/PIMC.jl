using BenchmarkTools: BenchmarkGroup, @benchmarkable
using PIMC: observe!

# The estimators that also take samples of open worms.
samples_open_worm(o) = o isa GreensFunction || o isa OneBodyDensityMatrix || o isa CondensateFraction

# The winding superfluid fraction with its local profile is a scenario of its own, next to the
# global one, and the Green's function on the momentum grid next to that on the shells.
scenario(o) = string(nameof(typeof(o)))
scenario(o::WindingSuperfluidFraction) =
    hasmethod(distribution, Tuple{typeof(o)}) ? "WindingSuperfluidFraction, local profile" : "WindingSuperfluidFraction"
scenario(::GreensFunction{MomentumGrid}) = "GreensFunction, momentum grid"

# Observables / <observable> / <workload>: one sample of a thermalised closed configuration.
# Observables / <observable> on an open worm / <workload>: one sample of an open worm, for the
# G-sector estimators; the chain is run into the G sector before each sample.
function benchmark_observables!(SUITE::BenchmarkGroup)
    for (name, build) in pairs(WORKLOADS)
        s, moves, observables = thermalised(build)
        to_sector!(s, moves, Sector.Z)
        for o in observables
            SUITE["Observables"][scenario(o)][string(name)] =
                @benchmarkable observe!($o, $s) setup = to_sector!($s, $moves, Sector.Z) seconds = 1
            samples_open_worm(o) || continue
            SUITE["Observables"][string(scenario(o), " on an open worm")][string(name)] =
                @benchmarkable observe!($o, $s) setup = to_sector!($s, $moves, Sector.G) seconds = 1
        end
    end
    return SUITE
end
