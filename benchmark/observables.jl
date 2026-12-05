using BenchmarkTools: BenchmarkGroup, @benchmarkable
using PIMC: observe!

# The estimators that sample open worms only: on a closed configuration they add to the
# denominator and return, which the closed benchmark would time at the timer floor.
samples_open_worm_only(o) = o isa GreensFunction || o isa OneBodyDensityMatrix || o isa RegionDensityMatrix

# The estimators timed on an open worm. OneBodyDensityMatrix, RegionDensityMatrix and
# CondensateFraction do their work on a worm of gap one only, which a sampled open worm
# rarely is, so an open worm drawn from the chain would time their early return too.
timed_on_open_worm(o) = o isa GreensFunction

# The winding superfluid fraction with its local profile is a scenario of its own, next to the
# global one, and the Green's function on the momentum grid next to that on the shells.
scenario(o) = string(nameof(typeof(o)))
scenario(o::WindingSuperfluidFraction) =
    hasmethod(distribution, Tuple{typeof(o)}) ? "WindingSuperfluidFraction, local profile" : "WindingSuperfluidFraction"
scenario(::GreensFunction{MomentumGrid}) = "GreensFunction, momentum grid"

# Observables / <observable> / <workload>: one sample of the closed start of the workload.
# Observables / <observable> on an open worm / <workload>: one sample of one open worm, drawn
# once from that start. Each benchmark times one fixed configuration, whatever the order in
# which the suite runs, so the minimum time is a property of the code alone.
function benchmark_observables!(SUITE::BenchmarkGroup, starts)
    for (name, start) in pairs(starts)
        closed, moves, observables = deepcopy(start)
        open_worm = deepcopy(closed)
        any(timed_on_open_worm, observables) && to_sector!(open_worm, moves, Sector.G)
        for o in observables
            if !samples_open_worm_only(o)
                SUITE["Observables"][scenario(o)][string(name)] = @benchmarkable observe!($o, $closed) seconds = 1
            end
            if timed_on_open_worm(o)
                SUITE["Observables"][string(scenario(o), " on an open worm")][string(name)] =
                    @benchmarkable observe!($o, $open_worm) seconds = 1
            end
        end
    end
    return SUITE
end
