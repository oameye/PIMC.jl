# Architecture

PathIntegralMonteCarlo.jl samples the imaginary-time path integral of N bosons in continuous space. Everything
below serves two contracts: the sampled distribution is exact for the chosen action
(detailed balance, tested against exact finite-M results), and the Monte Carlo loop is
statically dispatched, allocation-free and trimmable (the `inference`, `allocations` and trim gates).

## Module map

One Julia module, `PathIntegralMonteCarlo`, split into files with a strict include order. Each file depends
only on itself and files above it, a review rule. The exported and `public` names are listed
once, in `src/PathIntegralMonteCarlo.jl`; each is defined in the file that owns its responsibility below.

| File | Owns |
|---|---|
| `random.jl` | the counter-based generator `PhiloxStream`, and the two draws (`uniform`, `normal`) every move takes ([0087](decisions/0087-chains-side-by-side.md)) |
| `geometry.jl` | periodic box arithmetic, minimum-image distances, periodic images of links, free-particle bridges |
| `accumulator.jl` | online blocking analysis of scalars, ratios and histograms |
| `potentials.jl` | external one-body potentials (`HarmonicTrap`, `OpticalLattice`, `StandingWaves`; extension point) |
| `interactions.jl` | pair propagators (`HarmonicInteraction`, `ContactInteraction`, `LiebLinigerInteraction`, `HardRodInteraction`, `ScaledInteraction`; extension point) |
| `inverse_square.jl` | the inverse-square interaction g/r², its exact pair propagator in one, two and three dimensions, and the scaled Bessel function it sums |
| `pair_potentials.jl` | isotropic pair potentials (`AzizPotential`, `HardCorePotential`, `TabulatedPairPotential`, `read_lammps_table`; extension point), `PrimitivePairInteraction` with `CutoffMode`, and `PairPotentialInteraction` by matrix squaring |
| `ewald.jl` | three-dimensional periodic Ewald summation for Coulomb (`EwaldCoulombInteraction`) and aligned dipolar (`EwaldDipolarInteraction`) bosons ([0115](decisions/0115-ewald-long-range-interactions.md)) |
| `actions.jl` | the factorisation of one time step: `Primitive`, `TakahashiImada` and `Chin`, and the check that an action fits a potential and an interaction |
| `system.jl` | the configuration, its ensemble (`Canonical`, `GrandCanonical`) and sector, `ForceCache`, `CellList`, and every write to them; `positions` and `permutation` are read-only views |
| `pruning.jl` | pair-pruning queries over worldline bounds and cell lists: which particle pairs can interact |
| `moves.jl` | Metropolis-Hastings moves (`Displace`, `MultiTryDisplace`, `Reshape`, `Permute`, `OpenClose`, `AdvanceRecede`, `Swap`) and their bookkeeping (`MoveStats`) |
| `event_chain.jl` | rejection-free `EventChainDisplace` worldline move ([0108](decisions/0108-event-chain-worldline-move.md)) |
| `observables.jl` | estimators (energies, densities, pair correlations, structure factor, density ITCF, Green's function, density matrices, superfluidity, Luttinger parameter), distribution covariance, and observable checks |
| `run.jl` | the driver: move selection, tuned sampling interval ([0079](decisions/0079-tuned-sampling-interval.md)), `Until` stopping rule, chemical-potential tuning, argument validation |
| `replicas.jl` | independent `Replicas` of one setup, their derived streams, executors (`SerialEx`, `ThreadedEx`, `DistributedEx`, `MPIEx`) and observable pooling ([0086](decisions/0086-replicas-and-executors.md)) |
| `tempering.jl` | non-reversible (DEO) parallel `Tempering` in β, μ, potential or interaction strength ([0089](decisions/0089-non-reversible-tempering.md), [0101](decisions/0101-interaction-strength-replica-exchange.md)) |
| `state_io.jl` | versioned binary state files (`save_state`, `load_state!`, `pool_state!`, `run_checkpointed!`) with atomic rename ([0091](decisions/0091-state-files.md)) |
| `adaptive.jl` | `next_allocation` for adaptive replica allocation over parameter scans ([0093](decisions/0093-cluster-runs-and-adaptive-allocation.md)) |
| `chains.jl` | replicas stored side by side as `Chains` (each a `System` of views), `KernelEx` (1-thread and workgroup-per-chain), and the host loop ([0087](decisions/0087-chains-side-by-side.md), [0103](decisions/0103-gpu-workgroup-per-chain.md)) |
| `checkerboard.jl` | `CheckerboardEx` spatial domain decomposition for large-N bosons and parallel observables ([0109](decisions/0109-gpu-checkerboard-domain-decomposition.md), [0110](decisions/0110-gpu-checkerboard-bosons-and-observables.md)) |
| `population_annealing.jl` | GPU/batched sequential Monte Carlo cooling `anneal!` and free-energy estimator ([0090](decisions/0090-population-annealing.md)) |
| `gpu_tempering.jl` | GPU-resident `TemperingBatch` with device-side DEO swaps ([0092](decisions/0092-gpu-tempering.md)) |
| `ext/PIMCDistributedExt.jl` | `DistributedEx` methods on `Distributed` workers; exempt from trim ([0088](decisions/0088-distributed-executor.md)) |
| `ext/PIMCMPIExt.jl` | `MPIEx` methods for `Replicas` and coupled `Tempering` via `MPI.jl`; exempt from trim ([0094](decisions/0094-mpi-extension.md)) |
| `ext/PIMCKernelAbstractionsExt.jl` (+ `ext/PIMCKernelAbstractionsExt/*.jl`) | `KernelAbstractions`/`Adapt` device kernels for `Chains`, workgroup moves, `CheckerboardEx`, `TemperingBatch` and `anneal!`; exempt from trim |

```
potentials ─────────────────────┬────────────────────────┐
geometry ──┬──► interactions ───┼─┬──────────────────────┤
           │                    │ ├──► inverse_square ───┤
           │                    │ ├──► pair_potentials ──┤
           │                    │ ├──► ewald ────────────┤
           │                    └─┴──► actions ──────────┤
           └─────────────────────────────────────────────┼──► system ──► pruning ──┬──► moves, event_chain ──┬──► run ──► replicas ──► tempering, state_io, adaptive
                                                                                   └──► observables ◄────────┤               └──► chains ──► checkerboard, population_annealing, gpu_tempering
accumulator ─────────────────────────────────────────────────────────────────────────────────────────────────┘ (observables only)
```

`inverse_square.jl`, `pair_potentials.jl` and `ewald.jl` implement the interface of
`interactions.jl`, and `system.jl` reaches all of them through that interface only.
`interactions.jl` uses the minimum image of geometry; `actions.jl` checks a potential and an
interaction against an action; `system.jl` uses geometry, potentials, interactions and
actions; `observables.jl` also uses the accumulator and the pruning queries. Moves
(`moves.jl`, `event_chain.jl`) and measurements read the configuration; moves never reference
measurements, while G-sector estimators in `observables.jl` hold a one-way reference to
`OpenClose` for its sector weight ([0031](decisions/0031-g-sector-estimators.md)). Only `system.jl` writes the configuration (except parallel in-sweep device writes in `checkerboard.jl`, which resync via `system.jl` on writeback), and the driver `run.jl` coordinates
both. Above `run.jl`, `replicas.jl`, `tempering.jl`, `state_io.jl` and `adaptive.jl` compose
multi-replica and checkpointed workflows; `chains.jl`, `checkerboard.jl`,
`population_annealing.jl` and `gpu_tempering.jl` lay replicas side by side as views for
batched and device execution. The weak-dependency extensions (`PIMCDistributedExt`,
`PIMCMPIExt`, `PIMCKernelAbstractionsExt`) add distributed, MPI and GPU execution without
entering the core trimmable dependency graph.

## State ownership

| State | Owner | Invariant | Writers |
|---|---|---|---|
| bead positions `r` (dim × M × N), wrapped into [-L/2, L/2) | `System` | every coordinate in the box [-L/2, L/2) | `initialise_paths!` (construction), `write_chain!`, `move_worldline!`, `exchange_tails!`, `insert_worldline!`, `splice_worldline!`, `excise_worldline!`, `relabel_last!` (through `remove_worldline!` and `excise_worldline!`); `positions(s)` is read-only, and only the invariant tests write through `parent` |
| particle count `N` (`state[COUNT]`, read by `nparticles`) | `System` | N fixed in `Canonical`, 0 ≤ N ≤ capacity in `GrandCanonical`; particles 1..N present, arrays sized for the capacity | `insert_worldline!`, `splice_worldline!`, `relabel_last!` ([0030](decisions/0030-grand-canonical-worm.md)) |
| permutation `next` | `System` | a permutation of 1:N | `exchange_tails!`, `insert_worldline!`, `splice_worldline!`, `excise_worldline!`, `relabel_last!`; `permutation(s)` is read-only |
| worm (`state[HEAD]`, `state[SLICE]`, `state[GAP]`, `state[LIMIT]`, read by `worm_state`) | `System` | `head == slice == 0` when the gap is zero (closed configuration) | `set_worm!`; read through `worm_head`, `worm_tail` and `worm_gap` ([0027](decisions/0027-open-worldline-readers.md)) |
| potential cache `pot` (M × N) | `System` | `pot[j, p] == potential(V, r[:, j, p])` bit for bit | the same writers as `r` |
| force cache (dim × M × N forces, M sums, M stale flags), Takahashi-Imada with a pair potential only | `System` | a slice that is not stale holds the forces and the sum of squares that `trial_force_sum` returns for it, bit for bit | marked stale by the writers of `r`, `next` and `worm`; recomputed by `load_forces!` ([0068](decisions/0068-force-cache-of-the-total-force.md), [0066](decisions/0066-total-force-adopted.md)) |
| pair cache `pairs` (N × N × M, or 0 × 0 × 0 when `cache_pairs = false`) | `System` | when active (default when table ≤ 2 MiB), `pairs[q, p, j] == pairs[p, q, j] ==` the recomputed pair action of links j of p and q, bit for bit, when both are present, and zero when either is absent; when inactive, pair links are evaluated on the fly in O(N M) memory ([0096](decisions/0096-sparse-pairs-and-cell-lists.md)) | `initialise_paths!`, `commit_pairs!`, `commit_mutual_pairs!`, `commit_worldline_pairs!`, `exchange_tails!`, `clear_links!` and `insert_worldline!` (zeros), `splice_worldline!`, `excise_worldline!`, `relabel_last!` |
| cell list `cells` (`CellList`) | `System` | when finite-range pruning uses a cell grid, every present bead `(j, p)` sits in the cell of its position `r[:, j, p]` ([0096](decisions/0096-sparse-pairs-and-cell-lists.md), [0100](decisions/0100-cell-list-swap-and-observables.md)) | the same writers as `r`, plus `rebuild_cells!` |
| worldline radii `radius` (N) | `System` | every bead of p within `radius[p]` of its centre bead, when pruning is active | `refresh_bounds!`, `relabel_last!` |
| scratch buffers | `Workspace` in `System` | none across moves | moves |
| RNG | `System`: `rng`, and `choices` for the draws that do not depend on the configuration (the same `Xoshiro` for a system of its own, `PhiloxStream`s with counters stored in the batch for a chain of a batch); the seed for `rng_seed` | the only source of randomness; no (key, counter, label) of a `PhiloxStream` is used twice | every draw takes it explicitly, through `uniform`, `normal` and `rand(rng, range)` |
| move sizes and counters | each move, in arrays (a zero-dimensional cell for the size, `MoveStats.counts`) so that a batch of chains holds them per chain | tuned only in `thermalise!` | `tune!`, `record!` |
| accumulated samples | each observable; a G-sector estimator also holds the `OpenClose` whose C it divides by ([0031](decisions/0031-g-sector-estimators.md)) | | `observe!` |

`PathIntegralMonteCarlo.check_invariants(s)` verifies these invariants; `test/system/invariants.jl` runs it
after every workload.

## Not applicable

The package has no UI, network API, authentication, configuration files, environment
variables, logging or retry logic (state files write only to an `IO` or path the caller
passes, [0091](decisions/0091-state-files.md)). Invalid input raises an `ArgumentError`
at the API boundary, and `check_invariants` raises an `ErrorException` on a corrupted
configuration. Inside `thermalise!` and `measure!` neither moves nor observables throw: the
boundary checks rule out every mismatch first, and `VirialEnergy(s)` rejects an unconfined
potential or an interaction without a pair virial at construction. `observe!` called
directly with a system its measurement was not built for may raise a `BoundsError`.

See `decisions/` for the records behind these choices.
