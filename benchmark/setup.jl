using BenchmarkTools: BenchmarkGroup, @benchmarkable
using PathIntegralMonteCarlo: prepare_interaction

# Setup / <step> / <case>: one-off costs before sampling starts, which dominate short runs.
# One per prepared table and one System: the contact table of the workloads, the squared
# Aziz table of helium_N4_M20 and the default one to 6 Å in three dimensions (helium in
# kelvin and ångström at τ = 1/40 K⁻¹), the squared hard-core table of hard_spheres_N8_M12,
# and the first setup a user writes.
function benchmark_setup!(SUITE::BenchmarkGroup)
    contact = ContactInteraction(1.0; rmax = 3.0, ngrid = 32)
    SUITE["Setup"]["Contact propagator table"]["ngrid=32"] = @benchmarkable prepare_interaction($contact, 2, 0.1, 0.5) evals = 1 seconds = 1
    for (label, U, τ, λ) in (
            ("dim=3", PairPotentialInteraction(AzizPotential(); rmax = 3.5, ngrid = 40, nangle = 16, nsquare = 8), 0.025, 6.0596),
            ("dim=3, defaults, rmax=6", PairPotentialInteraction(AzizPotential(); rmax = 6.0), 0.025, 6.0596),
            ("hard core, dim=3", PairPotentialInteraction(HardCorePotential(0.5); rmax = 2.0, ngrid = 16, nangle = 8, nsquare = 4), 0.125, 0.5),
        )
        SUITE["Setup"]["Pair potential table"][label] = @benchmarkable prepare_interaction($U, 3, $τ, $λ) evals = 1 seconds = 1
    end
    build = defaults_N3_M12
    SUITE["Setup"]["System"]["defaults_N3_M12"] = @benchmarkable $build() evals = 1 seconds = 1
    return SUITE
end
