using BenchmarkTools: BenchmarkGroup, @benchmarkable

# The systems whose end-to-end throughput no Efficiency system measures: the harmonic pair
# interaction over all pairs, a contact gas at its largest hard core, hard spheres on a
# squared table, hard rods, the inverse-square interaction in one dimension (one Bessel
# function per link) and in three (a partial-wave sum per link), the Takahashi-Imada
# virial and Hessian in a trap, a box small enough that every link has periodic images, and
# bulk helium in the primitive approximation (bead terms, N = 64 over all pairs).
const SWEEP_WORKLOADS = (
    :pair_N2_M10, :hardcore_N16_M20, :hard_spheres_N8_M12, :hard_rods_N4_M16, :calogero_N4_M16,
    :inverse_square_N3_M8, :takahashi_trap_N2_M8, :images_N3_M4, :helium_primitive_N64_M50,
)

# Sweeps / Moves and observables / <workload>: 1000 steps of the full move set with its
# measurements, the end-to-end throughput of a production run. Every sample starts from a
# copy of the same configuration, moves, measurements and generator, so it runs the same
# trajectory.
function benchmark_sweeps!(SUITE::BenchmarkGroup, starts)
    for name in SWEEP_WORKLOADS
        start = starts[name]
        SUITE["Sweeps"]["Moves and observables"][string(name)] =
            @benchmarkable measure!(x[1], x[2], x[3]; steps = 1_000) setup = (x = deepcopy($start)) evals = 1 seconds = 1
    end
    return SUITE
end
