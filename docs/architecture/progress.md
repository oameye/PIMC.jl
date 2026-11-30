# Governance log

Each round lists what changed, the evidence that behaviour is preserved and what remains.
"Golden bit-identical" means every workload chain (positions and attempt counts) matches
`test/golden/` exactly.

## Round 1: canonical geometry (21a8710)

- One minimum-image kernel `squared_distance(x, y, L)` replaces five copies; one
  `link_geometry` replaces the two pair-link computations; `NoShift` replaces a boolean flag.
- `pair_sum` and the centre-of-mass move use `successor` instead of inline wrap logic.
- Golden split into an exact chain record and an energy record at 1000 ULP: the kinetic sum
  is re-associated, which moves the energy by 34 ULP while every chain stays bit-identical
  (checked against the previous recordings before re-recording).
- Evidence: full suite 74/74, golden 8/8.

## Round 2: one writer, one pruning module, one bridge (T4 to T10)

- `pruning.jl` owns every pruning query (`apart`, `mark_near!`, `window_radius`,
  `beyond_range`). `system.jl` owns every write to the configuration: `write_chain!`,
  `shift_worldline!`, `exchange_tails!` and `refresh_bounds!`. No move writes `r`, `pot`,
  `radius` or `next` directly, so a new cached per-bead quantity is added in one file.
- `PIMC.check_invariants(s)` (public, not exported) checks box, permutation, potential cache
  and worldline bounds; `test/system/invariants.jl` runs it after every workload and checks
  that it detects a corrupted configuration.
- `propose_bridge!` is the one bridge proposal of Reshape and Swap; the second
  `sample_bridge!` is gone and `levy_bridge!` accepts a column view instead of a point count.
- `shifted_total` replaces Swap's two copied log-sum-exp loops.
- `MoveStats` holds the four counters of every move; `Swap` is now immutable.
- Dead field `PairCorrelation.samples` deleted; `PairCorrelation` is immutable.
- Evidence: golden 8/8 bit-identical, full suite 83/83, allocations 4/4 workloads, inference,
  concrete types, ExplicitImports, JET and Aqua green.

## Round 3: enforceable interface and rules (T11 to T14)

- The extension interface is public and documented function by function, including the
  previously unstated requirement that `pair_virial` comes with `supports_virial(U) = true`.
  The Aqua gate now fails on any undocumented public name.
- `test/system/interface.jl` checks the generic contract of every exported potential and
  interaction (virial against finite differences, exact zeros beyond the range, hard core,
  pair virial against the link action) and fails when a new package type lacks an instance.
- `test/quality/source_rules.jl` walks the syntax of `src/` for the house rules that review
  used to carry: no `Union`, `Symbol`, `Nothing`, `missing`; explicit generators; no printing,
  `@fastmath` or mutable globals. Each rule was checked to fire on a seeded violation.
- The StrictMode gates live in `test/strict/` beside their environment; the Makefile and the
  CI matrix derive the gate lists from the directories.
- Decision records 0001 to 0011 written; AGENTS.md points at `docs/architecture/`.

## Remaining

T15 and T16 pending a decision (see `tasks.md`).
