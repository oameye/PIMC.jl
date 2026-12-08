# The benchmark suite (docs/architecture/decisions/0061-one-benchmark-suite.md): the
# Efficiency systems, which run outside BenchmarkTools (efficiency.jl), and `SUITE`, one
# diagnostic benchmark per code path, grouped as category / scenario / parameter. One file per
# category, each adding its group through a `benchmark_<category>!` function. Benchmarks pick
# their systems from the shared corpus in workloads/ by builder. Pull requests and the tracker
# run this suite through benchmark/run.jl, with the same settings.
# Local run and comparison with the previous run: make benchmark
using BenchmarkTools: BenchmarkGroup
using PIMC

include(joinpath(@__DIR__, "..", "workloads", "workloads.jl"))
include("efficiency.jl")

# The workload after 2·10⁴ thermalisation steps, run on to a closed configuration with the
# particle number it was built with. A grand-canonical workload then starts at a fixed N
# rather than at whatever N its chain reached, so that a change of the random-draw order
# does not change the size of the system the diagnostic groups time.
function benchmark_start(build)
    s, moves, observables = build()
    N = nparticles(s)
    thermalise!(s, moves; steps = 20_000)
    to_sector!(s, moves, Sector.Z)
    for _ in 1:100_000
        nparticles(s) == N && return s, moves, observables
        measure!(s, moves, (); steps = 10)
        to_sector!(s, moves, Sector.Z)
    end
    return error("$(nameof(build)) did not return to N = $N")
end

struct BenchmarkWorkload{B, S}
    build::B
    start::S
end

BenchmarkWorkload(build) = BenchmarkWorkload(build, benchmark_start(build))

# Each diagnostic benchmark shares the same typed, thermalised start for its workload.
const STARTS = (
    worm_N4_M16 = BenchmarkWorkload(WORKLOADS.worm_N4_M16),
    pair_N2_M10 = BenchmarkWorkload(WORKLOADS.pair_N2_M10),
    contact_N8_M20 = BenchmarkWorkload(WORKLOADS.contact_N8_M20),
    helium_N4_M20 = BenchmarkWorkload(WORKLOADS.helium_N4_M20),
    worm_contact_N4_M12 = BenchmarkWorkload(WORKLOADS.worm_contact_N4_M12),
    grand_canonical_N2_M10 = BenchmarkWorkload(WORKLOADS.grand_canonical_N2_M10),
    takahashi_lattice_N16_M25 = BenchmarkWorkload(WORKLOADS.takahashi_lattice_N16_M25),
    takahashi_pair_N3_M8 = BenchmarkWorkload(WORKLOADS.takahashi_pair_N3_M8),
    takahashi_grand_canonical_pair_N2_M8 = BenchmarkWorkload(WORKLOADS.takahashi_grand_canonical_pair_N2_M8),
    hardcore_N16_M20 = BenchmarkWorkload(WORKLOADS.hardcore_N16_M20),
    inverse_square_N3_M8 = BenchmarkWorkload(WORKLOADS.inverse_square_N3_M8),
    takahashi_trap_N2_M8 = BenchmarkWorkload(WORKLOADS.takahashi_trap_N2_M8),
    lattice_N16_M100 = BenchmarkWorkload(WORKLOADS.lattice_N16_M100),
    worm_free_N4_M8 = BenchmarkWorkload(WORKLOADS.worm_free_N4_M8),
    hard_spheres_N8_M12 = BenchmarkWorkload(WORKLOADS.hard_spheres_N8_M12),
    hard_rods_N4_M16 = BenchmarkWorkload(WORKLOADS.hard_rods_N4_M16),
    calogero_N4_M16 = BenchmarkWorkload(WORKLOADS.calogero_N4_M16),
    images_N3_M4 = BenchmarkWorkload(WORKLOADS.images_N3_M4),
)

include("moves.jl")
include("sweeps.jl")
include("observables.jl")
include("scaling.jl")
include("kernels.jl")
include("setup.jl")

const SUITE = BenchmarkGroup()
benchmark_moves!(SUITE)
benchmark_sweeps!(SUITE)
benchmark_observables!(SUITE)
benchmark_scaling!(SUITE)
benchmark_kernels!(SUITE)
benchmark_setup!(SUITE)
