using BenchmarkTools: BenchmarkGroup, @benchmarkable
using PIMC: prepare_interaction

# The workloads whose build time is that of a table timed below or of another workload:
# contact_N8_M20 and hardcore_N16_M20 build a contact table of ngrid = 32, helium_N4_M20 the
# pair potential table of dim=3, and takahashi_worm_contact_N4_M8 the table of
# worm_contact_N4_M12.
const SETUP_TIMED_AS_TABLE = (contact_N8_M20, hardcore_N16_M20, helium_N4_M20, takahashi_worm_contact_N4_M8)

# Setup / <step> / <case>: one-off costs before sampling starts, which dominate short runs.
function benchmark_setup!(SUITE::BenchmarkGroup)
    for (name, build) in pairs(WORKLOADS)
        build in SETUP_TIMED_AS_TABLE && continue
        SUITE["Setup"]["System"][string(name)] = @benchmarkable $build() seconds = 1
    end
    for ngrid in (32, 128)
        U = ContactInteraction(1.0; rmax = 3.0, ngrid)
        SUITE["Setup"]["Contact propagator table"]["ngrid=$ngrid"] =
            @benchmarkable prepare_interaction($U, 2, 0.1, 0.5) seconds = 1 evals = 1
    end
    # the squared pair action of helium (kelvin, ångström) at τ = 1/40 K⁻¹: the table of the
    # workload, and the default table up to 6 Å in three dimensions
    for (label, U, dim) in (
            ("dim=1", PairPotentialInteraction(AzizPotential(); rmax = 3.5, ngrid = 40, nangle = 16, nsquare = 8), 1),
            ("dim=2", PairPotentialInteraction(AzizPotential(); rmax = 3.5, ngrid = 40, nangle = 16, nsquare = 8), 2),
            ("dim=3", PairPotentialInteraction(AzizPotential(); rmax = 3.5, ngrid = 40, nangle = 16, nsquare = 8), 3),
            ("dim=3, defaults, rmax=6", PairPotentialInteraction(AzizPotential(); rmax = 6.0), 3),
        )
        SUITE["Setup"]["Pair potential table"][label] =
            @benchmarkable prepare_interaction($U, $dim, 0.025, 6.0596) seconds = 1 evals = 1
    end
    return SUITE
end
