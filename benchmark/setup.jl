using BenchmarkTools: BenchmarkGroup, @benchmarkable
using PIMC: prepare_interaction

# Setup / <step> / <case>: one-off costs before sampling starts, which dominate short runs.
function benchmark_setup!(SUITE::BenchmarkGroup)
    for (name, build) in pairs(WORKLOADS)
        SUITE["Setup"]["System"][string(name)] = @benchmarkable $build() seconds = 1
    end
    for ngrid in (32, 128)
        U = ContactInteraction2D(1.0; rmax = 3.0, ngrid)
        SUITE["Setup"]["Contact propagator table"]["ngrid=$ngrid"] =
            @benchmarkable prepare_interaction($U, 2, 0.1, 0.5) seconds = 1 evals = 1
    end
    return SUITE
end
