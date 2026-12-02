# Task pool

Status: **open**, **done** (with commit), **deliberately retained** (with reason), **pending** (needs a decision from the maintainer),
**rejected** (with reason). Every round must keep the golden runs bit-identical unless it
says otherwise.

## Inventory of entropy (scan of 2026-11-30)

| # | Finding | Where | Status |
|---|---|---|---|
| T1 | Min-image squared distance implemented five times | `free_log_propagator`, `torus_distance`, `overlaps`, `squared_distance`, inline in `thermodynamic_energy` | done (21a8710) |
| T2 | Pair-link geometry (rr, rr′, dd) implemented twice | `pair_link` (moves), `thermodynamic_energy` (measurements) | done (21a8710) |
| T3 | Successor of particle q written inline instead of `successor` | `pair_sum`, `CenterOfMass` | done (21a8710) |
| T4 | Pruning split between `system.jl` and `moves.jl` | `centre_slice` … `apart`, `window_radius`, `mark_near!` | done (round 2) |
| T5 | Writes to `r`, `pot`, `radius`, `next` scattered over three moves and the initialiser; adding a cached per-bead quantity touches six places | `write_interior!`, CenterOfMass accept, Swap tail exchange, `initialise_paths!` | done (round 2) |
| T6 | Cache invariants checked only indirectly (golden, pruning test) | | done (round 2): `check_invariants`, `test/system/invariants.jl` |
| T7 | Two functions named `sample_bridge!` with different contracts; Swap repeats the endpoint handling of the Reshape bridge | `geometry.jl`, `moves.jl` | done (round 2): `propose_bridge!`; `levy_bridge!` takes a view |
| T8 | Swap computes log Σ twice with copied logsumexp loops | `attempt!(::Swap)` | done (round 2): `shifted_total` |
| T9 | Move bookkeeping (four counters) copied into every move; `acceptance_ratio` relies on an implicit field contract of the abstract type | `CenterOfMass`, `Reshape`, `Swap` | done (round 2): `MoveStats`; the `stats` field contract is retained because the move set is closed (documented on `MonteCarloMove`, round 12) |
| T10 | Dead field `PairCorrelation.samples` | `measurements.jl` | done (round 2) |
| T11 | Extension interface half private: user types must extend `supports_virial`, `check_interaction`, `check_dimension`, which are not `public` | `interactions.jl`, `potentials.jl` | done (round 3): public, documented, `supports_virial` requirement stated |
| T12 | Interface completeness of package potentials and interactions not checked | | done (round 3): `test/system/interface.jl`; `Docs.undocumented_names` in the Aqua gate |
| T13 | House rules (no `Union`, no `Symbol` options, explicit RNG, no printing in `src`) enforced only by review | AGENTS.md | done (round 3): `test/quality/source_rules.jl` |
| T14 | Gate lists duplicated in the Makefile and the CI matrix; StrictMode gate files live in `test/quality` but run in `test/strict` | `Makefile`, `Quality.yml` | done (round 3): `test/strict/`, wildcard lists, CI listing job |
| T15 | Move scratch buffers live in the shared `Workspace`, so a new move edits `system.jl` | `Workspace` | deliberately retained (ADR 0006): decided against; revisit with the worm moves |
| T17 | `BinningAccumulator.haspending` duplicates the parity of `counts`; `ContactInteraction2D.rmin` duplicates `a` and `ngrid` the table size | `accumulator.jl`, `interactions.jl` | done (round 6) |
| T18 | The sweep driver in `moves.jl` called `measure!` from a later file, contradicting the documented dependency order | `moves.jl` | done (round 6): `run.jl`; `test/quality/layering.jl` |
| T19 | `Density` and `PermutationCycles` index under `@inbounds` with sizes from the system they were built for; a different system in `run!` read out of bounds | `measurements.jl` | done (round 6): `check_measurement`, called once by `run!` |
| T20 | Validation uneven: `PairCorrelation`, move constructors and step counts unchecked while `Density` checks | `measurements.jl`, `moves.jl` | done (round 6) |
| T21 | `contact_run` copied into two scenario files; dead `binned_error` kept Statistics in the test environment | `test/` | done (round 6) |
| T22 | Gate commands written twice: the TrimTrace workflow repeats `make trim`, the Quality matrix repeats the per-gate commands, `make jet` repeats `quality/jet` | `Makefile`, workflows | done (round 7): `make quality/<name>`, `make strict/<name>`; CI calls `make` |
| T23 | `positions(s)` returns the live position array "read-only by convention"; writing through it silently invalidates the potential cache and the worldline bounds | `system.jl` | done (round 10): read-only view `PIMC.Positions` (ADR 0013) |
| T24 | Decoupling of the sampler from setup-only dependencies (QuadGK, SpecialFunctions) held by inspection only | `interactions.jl` | done (round 9): `test/quality/dependencies.jl` |
| T16 | `VirialEnergy` validates the interaction on every `measure!` call instead of at construction | `measurements.jl` | done (round 5): `VirialEnergy(s)` checks once; breaking, `VirialEnergy()` removed |
| T25 | `interaction_range` contract ("zero when both ends are beyond R") weaker than pruning of the permutation's wrap link needs | `interactions.jl`, `pruning.jl` | done (round 12): "either end" (ADR 0004), contract test checks both one-sided cases |
| T26 | `estimate` reports error 0 below 32 samples | `accumulator.jl` | done (round 12): never below the naive error |
| T27 | `VirialEnergy` accepted an unconfined potential, where the virial theorem fails | `measurements.jl` | done (round 12): public `confining` trait |
| T28 | Infinite β, L, λ, invalid contact τ, λ, rmax, empty move tuples and sample-less results accepted | `system.jl`, `interactions.jl`, `run.jl`, `measurements.jl` | done (round 12) |
| T29 | Tests read the private fields `step` and `slices` to observe tuning | `test/moves/moves.jl` | done (round 12): public `move_size` |
| T30 | An unseeded run could not be reproduced | `system.jl` | done (round 12): seed stored, `rng_seed` |
| T31 | `levy_bridge!` took (λ, τ) while every other kernel takes (τ, λ) | `geometry.jl` | done (round 12): (τ, λ); the bridge depends on λτ only, so chains are unchanged |
| T32 | Largest distance to a centre written twice | `worldline_bound`, `window_radius` | done (round 12): `max_distance` |
| T33 | Finite-difference virial check written twice; source-tree walking written in three gates, one of them blind to subdirectories | `test/system/`, `test/quality/` | done (round 12): one check in `interface.jl` over every lattice; `test/helpers/source.jl` |
| T34 | Gate list computed by shell in CI beside the Makefile wildcard; strict environment instantiated twice in CI; TrimTrace and JuliaC unpinned; `test/trim-allow.txt` ignored by `*.txt` | `Quality.yml`, `Makefile`, `.gitignore` | done (round 12): `make gates`, pinned versions, allowlist unignored |
| T35 | Cycle walk written in `CenterOfMass` and `PermutationCycles` | `moves.jl`, `measurements.jl` | deliberately retained: five lines with different outputs (members and marks against lengths); sharing would add a buffer to the measurement or a closure to the move |
| T36 | σ = 2λτ written in three functions of `interactions.jl` | `interactions.jl` | deliberately retained: the definition of the relative diffusion scale, stated in the docstring; a helper would name a single product |
| T37 | Hard-core exception of the range contract unstated; module-map gate blind to `public` outside `PIMC.jl`; non-finite model parameters accepted; `FreeSpace` in no workload | `interactions.jl`, `layering.jl`, `potentials.jl`, `workloads.jl` | done (round 13) |
| T38 | Single-writer rule claimed as gated but unchecked; measurement coverage listed by hand; `PairCorrelation` check duplicated; derivative contract untested; stale docs on pruning ownership, writers and new-move cost; benchmark job compared stacked PRs with the old default branch | `source_rules.jl`, `invariants.jl`, `measurements.jl`, `interface.jl`, docs, `Benchmark.yml` | done (round 14) |
| T39 | `ContactInteraction2D` repeated the system's τ and λ, guarded by `check_interaction` | `interactions.jl`, `system.jl` | done (round 15): spec plus `prepare_interaction`; `ContactPropagator2D` for shared tables |
| T40 | `@inbounds` held only by review; four sites reachable out of range through public constructors or functions | `accumulator.jl`, `potentials.jl`, `interactions.jl`, `geometry.jl`, `system.jl`, `moves.jl` | done (round 17): constructor-fixed shapes, entry checks, `# bounds:` gate in `source_rules.jl` |
| T41 | Worm algorithm absent (issue #3): permutations only through `Swap`; the thesis left WA-PIMC with an unexplained energy bias | `system.jl`, `moves.jl`, `run.jl` | done (round 18): canonical worm, ADR 0014, docs/derivations.md §12; grand-canonical variant (#17), G-sector estimators (#18) and G-sector mixing (#16) deferred |
