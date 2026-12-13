# Architecture

PIMC.jl samples the imaginary-time path integral of N bosons in continuous space. Everything
below serves two contracts: the sampled distribution is exact for the chosen action
(detailed balance, tested against exact finite-M results), and the Monte Carlo loop is
statically dispatched, allocation-free and trimmable (the `inference`, `allocations` and trim gates).

## Module map

One Julia module, `PIMC`, split into files with a strict include order. Each file depends
only on itself and files above it, a review rule. The exported and `public` names are listed
once, in `src/PIMC.jl`; each is defined in the file that owns its responsibility below.

| File | Owns |
|---|---|
| `random.jl` | the counter-based generator `PhiloxStream`, and the two draws (`uniform`, `normal`) every move takes ([0087](decisions/0087-chains-side-by-side.md)) |
| `geometry.jl` | periodic box arithmetic, minimum-image distances, periodic images of links, free-particle bridges |
| `accumulator.jl` | online blocking analysis of scalars, ratios and histograms |
| `potentials.jl` | external one-body potentials (extension point) |
| `interactions.jl` | pair propagators (extension point) |
| `inverse_square.jl` | the inverse-square interaction g/r², its exact pair propagator in one, two and three dimensions, and the scaled Bessel function it sums |
| `pair_potentials.jl` | isotropic pair potentials (extension point) and their pair action by matrix squaring, tabulated when a system is built |
| `actions.jl` | the factorisation of one time step: the primitive, Takahashi-Imada and Chin actions, and the check that an action fits a potential and an interaction |
| `system.jl` | the configuration, its ensemble and sector, and every write to it; `positions` and `permutation` are read-only views |
| `pruning.jl` | pair-pruning queries over the worldline bounds that `system.jl` maintains: which particle pairs can interact |
| `moves.jl` | Metropolis–Hastings moves and their bookkeeping (MoveStats) |
| `observables.jl` | estimators, distribution covariance, and the check that an observable fits a system |
| `run.jl` | the driver: move selection, observation schedule, argument validation |
| `replicas.jl` | independent replicas of one setup, their derived streams, the executors that run them and the pooling of their observables ([0086](decisions/0086-replicas-and-executors.md)) |
| `chains.jl` | the replicas of a `Replicas` stored side by side as chains, each a `System` of views, the executor `KernelEx` that runs them and their loop on CPU threads ([0087](decisions/0087-chains-side-by-side.md)) |
| `ext/PIMCDistributedExt.jl` | the methods of `DistributedEx`: replicas sent to worker processes, run there and brought back; loaded with `Distributed`, not covered by the trim check ([0088](decisions/0088-distributed-executor.md)) |

```
potentials ─────────────────────┬────────────────────────┐
geometry ──┬──► interactions ───┼─┬──────────────────────┤
           │                    │ ├──► inverse_square ───┤
           │                    │ ├──► pair_potentials ──┤
           │                    └─┴──► actions ──────────┤
           └─────────────────────────────────────────────┼──► system ──► pruning ──┬──► moves ─────────┬──► run ──► chains
                                                                                   └──► observables ◄──┤
accumulator ───────────────────────────────────────────────────────────────────────────────────────────┘ (observables only)
```

`inverse_square.jl` and `pair_potentials.jl` implement the interface of `interactions.jl`,
one for the inverse-square interaction and one for a squared pair potential, and
`system.jl` reaches both through that interface only. `interactions.jl` uses the minimum
image of geometry; `actions.jl` checks a potential and an interaction against an action;
`system.jl` uses geometry, potentials, interactions and actions; `observables.jl` also uses the accumulator and the pruning queries. Moves
and measurements read the configuration and use none of each other's names; only
`system.jl` writes the configuration, and the driver `run.jl` is the only file that knows
both. `replicas.jl` uses the driver and the accumulators and nothing uses it. `chains.jl` builds systems, moves and observables of views and calls the driver on
them; the package extension `PIMCKernelAbstractionsExt` adds the loop over chains on a device
and nothing else.

## State ownership

| State | Owner | Invariant | Writers |
|---|---|---|---|
| bead positions `r` (dim × M × N), wrapped into [-L/2, L/2) | `System` | every coordinate in the box [-L/2, L/2) | `initialise_paths!` (construction), `write_chain!`, `move_worldline!`, `exchange_tails!`, `insert_worldline!`, `splice_worldline!`, `excise_worldline!`, `relabel_last!` (through `remove_worldline!` and `excise_worldline!`); `positions(s)` is read-only, and only the invariant tests write through `parent` |
| particle count `N` (`state[COUNT]`, read by `nparticles`) | `System` | N fixed in `Canonical`, 0 ≤ N ≤ capacity in `GrandCanonical`; particles 1..N present, arrays sized for the capacity | `insert_worldline!`, `splice_worldline!`, `relabel_last!` ([0030](decisions/0030-grand-canonical-worm.md)) |
| permutation `next` | `System` | a permutation of 1:N | `exchange_tails!`, `insert_worldline!`, `splice_worldline!`, `excise_worldline!`, `relabel_last!`; `permutation(s)` is read-only |
| worm (`state[HEAD]`, `state[SLICE]`, `state[GAP]`, `state[LIMIT]`, read by `worm_state`) | `System` | `head == slice == 0` when the gap is zero (closed configuration) | `set_worm!`; read through `worm_head`, `worm_tail` and `worm_gap` ([0027](decisions/0027-open-worldline-readers.md)) |
| potential cache `pot` (M × N) | `System` | `pot[j, p] == potential(V, r[:, j, p])` bit for bit | the same writers as `r` |
| force cache (dim × M × N forces, M sums, M stale flags), Takahashi-Imada with a pair potential only | `System` | a slice that is not stale holds the forces and the sum of squares that `trial_force_sum` returns for it, bit for bit | marked stale by the writers of `r`, `next` and `worm`; recomputed by `load_forces!` ([0068](decisions/0068-force-cache-of-the-total-force.md), [0066](decisions/0066-total-force-adopted.md)) |
| pair cache `pairs` (N × N × M), interacting systems only | `System` | `pairs[q, p, j] == pairs[p, q, j] ==` the recomputed pair action of links j of p and q, bit for bit, when both are present, and zero when either is absent; a commit writes only the partners its move listed as near, the others holding zero already ([0043](decisions/0043-near-lists-not-cell-lists.md)) | `initialise_paths!`, `commit_pairs!`, `commit_mutual_pairs!`, `commit_worldline_pairs!`, `exchange_tails!`, `clear_links!` and `insert_worldline!` (zeros), `splice_worldline!`, `excise_worldline!`, `relabel_last!` |
| worldline radii `radius` (N) | `System` | every bead of p within `radius[p]` of its centre bead, when pruning is active | `refresh_bounds!`, `relabel_last!` |
| scratch buffers | `Workspace` in `System` | none across moves | moves |
| RNG | `System`: `rng`, and `choices` for the draws that do not depend on the configuration (the same `Xoshiro` for a system of its own, `PhiloxStream`s with counters stored in the batch for a chain of a batch); the seed for `rng_seed` | the only source of randomness; no (key, counter, label) of a `PhiloxStream` is used twice | every draw takes it explicitly, through `uniform`, `normal` and `rand(rng, range)` |
| move sizes and counters | each move, in arrays (a zero-dimensional cell for the size, `MoveStats.counts`) so that a batch of chains holds them per chain | tuned only in `thermalise!` | `tune!`, `record!` |
| accumulated samples | each observable; a G-sector estimator also holds the `OpenClose` whose C it divides by ([0031](decisions/0031-g-sector-estimators.md)) | | `observe!` |

`PIMC.check_invariants(s)` verifies these invariants; `test/system/invariants.jl` runs it
after every workload.

## Not applicable

The package has no UI, network API, persistence, authentication, configuration files,
environment variables, logging or retry logic. Invalid input raises an `ArgumentError`
at the API boundary, and `check_invariants` raises an `ErrorException` on a corrupted
configuration. Inside `thermalise!` and `measure!` neither moves nor observables throw: the
boundary checks rule out every mismatch first, and `VirialEnergy(s)` rejects an unconfined
potential or an interaction without a pair virial at construction. `observe!` called
directly with a system its measurement was not built for may raise a `BoundsError`.

See `decisions/` for the records behind these choices.
