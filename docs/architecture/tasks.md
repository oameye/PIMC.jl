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
| T9 | Move bookkeeping (four counters) copied into every move; `acceptance_ratio` relies on an implicit field contract of the abstract type | `CenterOfMass`, `Reshape`, `Swap` | done (round 2): `MoveStats` |
| T10 | Dead field `PairCorrelation.samples` | `measurements.jl` | done (round 2) |
| T11 | Extension interface half private: user types must extend `supports_virial`, `check_interaction`, `check_dimension`, which are not `public` | `interactions.jl`, `potentials.jl` | done (round 3): public, documented, `supports_virial` requirement stated |
| T12 | Interface completeness of package potentials and interactions not checked | | done (round 3): `test/system/interface.jl`; `Docs.undocumented_names` in the Aqua gate |
| T13 | House rules (no `Union`, no `Symbol` options, explicit RNG, no printing in `src`) enforced only by review | AGENTS.md | done (round 3): `test/quality/source_rules.jl` |
| T14 | Gate lists duplicated in the Makefile and the CI matrix; StrictMode gate files live in `test/quality` but run in `test/strict` | `Makefile`, `Quality.yml` | done (round 3): `test/strict/`, wildcard lists, CI listing job |
| T15 | Move scratch buffers live in the shared `Workspace`, so a new move edits `system.jl` | `Workspace` | deliberately retained (ADR 0006): reopened with the worm design |
| T17 | `BinningAccumulator.haspending` duplicates the parity of `counts`; `ContactInteraction2D.rmin` duplicates `a` and `ngrid` the table size | `accumulator.jl`, `interactions.jl` | done (round 6) |
| T18 | The sweep driver in `moves.jl` called `measure!` from a later file, contradicting the documented dependency order | `moves.jl` | done (round 6): `run.jl`; `test/quality/layering.jl` |
| T19 | `Density` and `PermutationCycles` index under `@inbounds` with sizes from the system they were built for; a different system in `run!` read out of bounds | `measurements.jl` | done (round 6): `check_measurement`, called once by `run!` |
| T20 | Validation uneven: `PairCorrelation`, move constructors and step counts unchecked while `Density` checks | `measurements.jl`, `moves.jl` | done (round 6) |
| T21 | `contact_run` copied into two scenario files; dead `binned_error` kept Statistics in the test environment | `test/` | done (round 6) |
| T22 | Gate commands written twice: the TrimTrace workflow repeats `make trim`, the Quality matrix repeats the per-gate commands, `make jet` repeats `quality/jet` | `Makefile`, workflows | done (round 7): `make quality/<name>`, `make strict/<name>`; CI calls `make` |
| T23 | `positions(s)` returns the live position array "read-only by convention"; writing through it silently invalidates the potential cache and the worldline bounds | `system.jl` | done (round 9): documented contract, API unchanged; `check_invariants` detects violations. A read-only view would change a public return type |
| T24 | Decoupling of the sampler from setup-only dependencies (QuadGK, SpecialFunctions) held by inspection only | `interactions.jl` | done (round 9): `test/quality/dependencies.jl` |
| T16 | `VirialEnergy` validates the interaction on every `measure!` call instead of at construction | `measurements.jl` | done (round 5): `VirialEnergy(s)` checks once; breaking, `VirialEnergy()` removed |
