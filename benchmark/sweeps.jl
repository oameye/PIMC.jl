using BenchmarkTools: BenchmarkGroup, @benchmarkable

# The systems whose end-to-end throughput no Efficiency system measures: the harmonic pair
# interaction over all pairs, a contact gas at its largest hard core, hard spheres on a
# squared table, hard rods, the inverse-square interaction in one dimension (one Bessel
# function per link) and in three (a partial-wave sum per link), the Takahashi-Imada
# virial and Hessian in a trap, and a box small enough that every link has periodic images.
const SWEEP_WORKLOADS = (
    STARTS.pair_N2_M10, STARTS.hardcore_N16_M20, STARTS.hard_spheres_N8_M12, STARTS.hard_rods_N4_M16,
    STARTS.calogero_N4_M16, STARTS.inverse_square_N3_M8, STARTS.takahashi_trap_N2_M8, STARTS.images_N3_M4,
)

# Sweeps / Moves and observables / <workload>: 1000 steps of the full move set with its
# measurements, the end-to-end throughput of a production run. Every sample starts from a
# copy of the same configuration, moves, measurements and generator, so it runs the same
# trajectory.
function benchmark_sweeps!(SUITE::BenchmarkGroup)
    for workload in SWEEP_WORKLOADS
        start = workload.start
        SUITE["Sweeps"]["Moves and observables"][string(nameof(workload.build))] =
            @benchmarkable measure!(x[1], x[2], x[3]; steps = 1_000) setup = (x = deepcopy($start)) evals = 1 seconds = 1
    end
    return SUITE
end
