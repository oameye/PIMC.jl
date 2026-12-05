# Architecture

PIMC.jl samples the imaginary-time path integral of N bosons in continuous space. Everything
below serves two contracts: the sampled distribution is exact for the chosen action
(detailed balance, tested against exact finite-M results), and the Monte Carlo loop is
statically dispatched, allocation-free and trimmable (the `inference`, `allocations` and trim gates).

## Module map

One Julia module, `PIMC`, split into files with a strict include order. Each file depends
only on itself and files above it. The last column lists every exported or `public` name,
each under the file that defines it. Both are review rules.

| File | Owns | Public surface |
|---|---|---|
| `geometry.jl` | periodic box arithmetic, minimum-image distances, periodic images of links, free-particle bridges | `levy_bridge!` |
| `accumulator.jl` | online blocking analysis | `BinningAccumulator`, `RatioAccumulator`, `estimate` |
| `potentials.jl` | external one-body potentials (extension point) | `AbstractPotential`, `NoPotential`, `HarmonicTrap`, `OpticalLattice`, `lattice_angles`, `potential`, `virial`, `potential_and_gradient!`, `hessian!`, `is_confining`, `cloud_size`, `check_dimension`, `periods` |
| `interactions.jl` | pair propagators (extension point) | `AbstractInteraction`, `NoInteraction`, `HarmonicInteraction`, `ContactInteraction`, `LiebLinigerInteraction`, `HardRodInteraction`, `pair_action`, `pair_action_derivative`, `pair_virial`, `link_geometry`, `interaction_range`, `has_virial`, `is_exact_propagator`, `is_pair_propagator`, `prepare_interaction`, `ContactPropagator` |
| `inverse_square.jl` | the inverse-square interaction g/r², its exact pair propagator in one, two and three dimensions, and the scaled Bessel function it sums | `InverseSquareInteraction`, `InverseSquarePropagator`, `scaled_besseli` |
| `pair_potentials.jl` | isotropic pair potentials (extension point) and their pair action by matrix squaring, tabulated when a system is built | `AbstractPairPotential`, `pair_potential`, `core_radius`, `AzizPotential`, `HardCorePotential`, `PairPotentialInteraction`, `PairPotentialPropagator` |
| `system.jl` | the configuration and every write to it; `positions` and `permutation` are read-only views | `System`, `nparticles`, `nslices`, `timestep`, `rng_seed`, `positions`, `permutation`, `check_invariants`, `Sector`, `sector`, `worm_head`, `worm_tail`, `worm_gap` |
| `pruning.jl` | pair-pruning queries over the worldline bounds that `system.jl` maintains: which particle pairs can interact | none |
| `moves.jl` | Metropolis–Hastings moves and their bookkeeping (MoveStats) | `AbstractMove`, `Displace`, `Reshape`, `Permute`, `OpenClose`, `AdvanceRecede`, `Swap`, `canonical_moves`, `worm_moves`, `move_size`, `sector_weight`, `acceptance_rate`, `attempts` |
| `observables.jl` | estimators, and the check that an observable fits a system | `ThermodynamicEnergy`, `VirialEnergy`, `Density`, `PairDistance`, `PermutationCycles`, `WindingNumber`, `WindingSuperfluidFraction`, `RotationalSuperfluidFraction`, `GreensFunction`, `MomentumShells`, `MomentumGrid`, `OneBodyDensityMatrix`, `CondensateFraction`, `RegionDensityMatrix`, `Cells`, `Shell`, `natural_orbital`, `distribution`, `observe!` |
| `run.jl` | the driver: move selection, observation schedule, argument validation | `thermalise!`, `measure!`, `Until`, `to_sector!` |

```
potentials ─────────────────────────┐
interactions ─┬─────────────────────┤
              ├──► inverse_square ──┤
              └──► pair_potentials ─┼──► system ──► pruning ──┬──► moves ─────────┬──► run
geometry ───────────────────────────┘                         └──► observables ◄──┤
accumulator ──────────────────────────────────────────────────────────────────────┘ (observables only)
```

`inverse_square.jl` and `pair_potentials.jl` implement the interface of `interactions.jl`,
one for the inverse-square interaction and one for a squared pair potential, and
`system.jl` reaches both through that interface only. `system.jl` uses geometry, potentials
and interactions; `observables.jl` also uses the accumulator and the pruning queries. Moves
and measurements read the configuration and use none of each other's names; only
`system.jl` writes the configuration, and the driver `run.jl` is the only file that knows
both.

## State ownership

| State | Owner | Invariant | Writers |
|---|---|---|---|
| bead positions `r` (dim × M × N), wrapped into [-L/2, L/2) | `System` | every coordinate in the box [-L/2, L/2) | `initialise_paths!` (construction), `write_chain!`, `move_worldline!`, `exchange_tails!`, `insert_worldline!`, `remove_worldline!`; `positions(s)` is read-only, and only the invariant tests write through `parent` |
| particle count `N` (`count`, a `Ref`, read by `nparticles`) | `System` | N fixed in `Canonical`, 0 ≤ N ≤ capacity in `GrandCanonical`; particles 1..N present, arrays sized for the capacity | `insert_worldline!`, `remove_worldline!` ([0030](decisions/0030-grand-canonical-worm.md)) |
| permutation `next` | `System` | a permutation of 1:N | `exchange_tails!`, `insert_worldline!`, `remove_worldline!`; `permutation(s)` is read-only |
| worm `worm` (head, slice, gap) | `System` | `head == slice == 0` when the gap is zero (closed configuration) | `set_worm!`; read through `worm_head`, `worm_tail` and `worm_gap` ([0027](decisions/0027-open-worldline-readers.md)) |
| potential cache `pot` (M × N) | `System` | `pot[j, p] == potential(V, r[:, j, p])` bit for bit | the same writers as `r` |
| pair cache `pairs` (N × N × M), interacting systems only | `System` | `pairs[q, p, j] == pairs[p, q, j] ==` the recomputed pair action of links j of p and q, bit for bit, when both are present, and zero when either is absent; a commit writes only the partners its move listed as near, the others holding zero already ([0043](decisions/0043-near-lists-not-cell-lists.md)) | `initialise_paths!`, `commit_pairs!`, `commit_mutual_pairs!`, `commit_worldline_pairs!`, `exchange_tails!`, `clear_links!` and `insert_worldline!` (zeros) |
| worldline radii `radius` (N) | `System` | every bead of p within `radius[p]` of its centre bead, when pruning is active | `refresh_bounds!` |
| scratch buffers | `Workspace` in `System` | none across moves | moves |
| RNG | `System` (`Xoshiro`, and its seed for `rng_seed`) | the only source of randomness | every draw takes it explicitly |
| move sizes and counters | each move | tuned only in `thermalise!` | `tune!`, `record!` |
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
