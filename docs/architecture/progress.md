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

## Round 4: independent review

An independent review confirmed the refactor claim (old and new golden chains decoded and
compared; `check_invariants` after every step of 3000 on all workloads) and found gates weaker
than documented. Fixed:

- `source_rules.jl` now rejects symbol literals other than field names, qualified names
  (`Base.@fastmath`, `Core.Union`, `Random.rand()`), every draw function of `Random`, any
  mention of the global generator, logging macros and non-literal global constants, and it
  walks subdirectories of `src/`. Each case was seeded and caught.
- The interface coverage check includes parametric types.
- `check_invariants` no longer writes the bounds it checks; the test seeds a stale bound and an
  out-of-box bead as well as a stale potential, and checks the invariants after every step.
- `interaction_range` documents the condition pruning relies on (both link ends beyond R).
- `make quality` fails if a gate directory is empty.
- ADR 0007, ADR 0008 and the README no longer claim what the code does not do.

Runtime against the base branch: equal within run-to-run noise on all four workloads (best of
five runs of 50 000 steps; lattice at most 2 % slower, contact equal).

## Round 5: validate measurements at construction (T16)

- `VirialEnergy(s)` checks once that the interaction has a pair virial, so `measure!` is a
  plain accumulation and the hot path no longer carries an error branch with string
  interpolation. Breaking: `VirialEnergy()` is removed; all callers (workloads, examples,
  scenario tests, the trim program) migrated. Approved by the maintainer.
- `test/measurements/virial.jl` checks acceptance and rejection at construction.

## Round 6: derived state, layering, validation (T17 to T21)

- Redundant stored state derived instead: the accumulator's pending flag is the parity of its
  count, the contact table starts at `a` and knows its own size.
- The driver (`step!`, move selection, measurement schedule, `thermalise!`, `run!`) moved to
  `src/run.jl`, included last; moves and measurements no longer depend on each other.
  `test/quality/layering.jl` checks that every file uses only names from itself and earlier
  files; it reports the old `moves.jl` to `measure!` dependency when run on the previous tree.
- `run!` checks once that every measurement fits the system (`check_measurement`), which
  closes an out-of-bounds write under `@inbounds`. Move constructors, `PairCorrelation` and
  step counts reject invalid arguments. Previously accepted degenerate windows
  (`Reshape(1)`, `Swap(1)`, silently widened to 2) now throw.
- Test duplication removed; the test environment no longer depends on Statistics.
- Evidence: golden 8/8 passing (chains bit-identical; energy means equal, compared within
  1000 ULP), suite 145/145, quality and strict gates green. The accumulator change was checked
  separately: old and new `push!` give identical sums, squares, counts and pending values over
  3 000 017 samples.

## Round 7: one home for gate commands (T22)

- The Makefile holds every gate command; `make quality/<name>` and `make strict/<name>` run
  one gate, and the Quality and TrimTrace workflows call these targets instead of repeating
  the commands. `make trim` instantiates the test environment itself. `make jet` is removed
  in favour of `make quality/jet`.

## Round 8: independent review of rounds 6 and 7

The review confirmed the refactor claims and found the layering gate weaker than ADR 0012
said. Fixed:

- Ownership follows `function f end` declarations, so a method or stub in an earlier file is
  reported; qualified `PIMC.f` uses, macros and definitions in top-level conditionals count.
  Local variables, arguments, field names and callable-object methods no longer give false
  positives. Moves and measurements are checked for independence in both directions. Each
  case was seeded in a copy of `src/` and behaved as intended.
- `run!` also checks a `VirialEnergy` against the system's interaction; the constructor and the
  run-time check share one implementation.
- `Density` and `PermutationCycles` index their buffers with bounds checks, since `measure!`
  is public and can be called directly with another system.
- `make strict/<name>` instantiates its environment; ADR 0012, the README dependency diagram
  and the round 6 evidence line now say what the code does.

## Round 9: full audit, open items closed

- Fresh audit of every area in `audit.md`, with evidence and the gate that holds each result.
- `test/quality/dependencies.jl` follows calls by name from the sampler's entry points and
  fails if any reaches QuadGK or SpecialFunctions; a seeded Bessel call in the contact pair
  action is reported.
- T23 first resolved by documenting the no-write rule; superseded in round 10.
- T15 resolved as retained (ADR 0006): per-move buffers would break either the move
  constructors or the zero-allocation contract; reopened with the worm design.

## Round 10: design decisions taken

The maintainer delegated the open design decisions, to be taken on their merits.

- T23: `positions(s)` returns a read-only view (ADR 0013, options weighed there). Writing
  raises `CanonicalIndexError`; `parent` is the documented escape hatch, used only by the
  invariant tests. Behaviour change: the return type is an `AbstractArray`, not an `Array`.
- T15: the shared workspace is kept (ADR 0006, reasons recorded); revisited with the worm moves.
- Trim regression from round 8 found and fixed: `run!` checked measurements with `foreach`
  over a closure, and for a measurement whose check always throws (`VirialEnergy` on a contact
  system) `foldl` cannot be inferred, which `--trim=safe` rejects. The check now recurses over
  the tuple like `measure_all!`. The error messages of the boundary checks no longer
  interpolate types. Round 8 had skipped the local trim run; every round now runs `make trim`.
- Evidence: suite 151/151, quality, strict, `make trim` (0 errors) and `make trim-exe` (PASS).

## Round 11: independent review of rounds 9 and 10

The review confirmed the read-only view (reads as fast as the array, every write path
rejected) and the `check_all` fix (allocation proofs pass), and showed the dependency gate
was not sound. Fixed:

- `dependencies.jl` records return-annotated methods and inner constructors, walks
  conditionals, treats qualified access to a setup-only module as a use, treats every `Base`
  method and callable object as reachable (indexing, iteration and broadcasting call them
  without naming them), and starts from `run!` and `thermalise!`. The four mutants that
  passed before (return-annotated helper and root, qualified `SpecialFunctions.besselj0`,
  a `getindex` method) and the control are all reported.
- The review found that a broadcast from the view into its parent does not unalias. The fix
  (`Base.dataids`, `Base.unaliascopy`) uses non-public Base API, which the ExplicitImports gate
  rejects; since only the `parent` escape hatch can write, its docstring warns instead
  (ADR 0013).
- ADR 0006 states the real obstacle to lazily sized per-move buffers (the static allocation
  proof), and ADR 0013 no longer claims `System` enforces the invariant against `parent`.

## Round 12: independent audit of every area

A fresh full audit (correctness, API, duplication, toolchain, docs) produced the work below.

### 12a: correctness and validation

- Pruning contract stated as "zero when either end is beyond R" (ADR 0004). The old text
  ("both ends") was weaker than pruning needs: the wrap link of a permutation may be skipped
  while its far end is in range. The contact propagator already met the stronger contract, so
  no result changes; the contract test now checks both one-sided cases.
- `estimate` never reports less than the naive error. Before, with fewer than 32 samples no
  level qualified and the error was 0.
- `VirialEnergy` requires `confining(potential)`, a new public trait (`HarmonicTrap` with k > 0);
  on `FreeSpace` the virial theorem does not hold.
- Validation: infinite β, L or λ; contact τ, λ and rmax; an empty move tuple; results read
  before any sample (`pair_distribution`, `cycle_distribution`) now throw like `density`.
- Module-map gate (layering.jl): the README table lists every exported or public name under
  its owning file, checked against `src/PIMC.jl` and the ownership analysis.
- Evidence: suite 164/164, quality, strict (golden bit-identical), `make trim` 0 errors.

### 12b to 12d: API, duplication, toolchain

- API: `move_size(m)` (exported) replaces test reads of private fields; `System` stores its
  seed (`rng_seed(s)`; round 14 stores it as `Int128`, so every previously valid seed keeps
  its stream); `levy_bridge!(rng, bridge, L, τ, λ)` follows the
  (τ, λ) order of the interaction interface. `MonteCarloMove` is documented as a closed set
  whose instances belong to one chain.
- Duplication: `max_distance` in geometry serves the worldline and window bounds; one
  finite-difference virial check over every lattice; `test/helpers/source.jl` gives the three
  syntax gates one view of the source tree (the dependency gate now sees subdirectories).
  Two near-duplicates retained with reasons (T35, T36).
- Toolchain: `make gates` is the only gate list and feeds the CI matrix; CI no longer
  instantiates the strict environment twice; TrimTrace and JuliaC are pinned beside Runic;
  `test/trim-allow.txt` can be committed. `MIN_BLOCKS` and `PLACEMENT_ATTEMPTS` named.
- Docs: `audit.md` carries the register of every duplicate and deviation found in rounds 1
  to 12 with its final state; README and audit claims corrected (where `measure!` can throw,
  where `positions` can be written).
- Evidence: suite 178/178, quality, strict (golden bit-identical, not re-recorded),
  `make trim` 0 errors, `make trim-exe` PASS.

## Round 13: independent review of round 12 and a fresh scan

The review found no sampling bug and confirmed pruning under the either-end contract for every
link, the seed handling, the argument swap and `max_distance`. Fixed:

- The contract text now states the hard-core exception the contact propagator relies on: a
  link with one end inside the core stays `-Inf` even when the other end is beyond R. Testing
  the core first is required (an overlapping bead may have both of its links reaching beyond
  R), and pruning loses no overlap (ADR 0004). The contract test covers the case.
- The module-map gate read `export`/`public` by regex from `PIMC.jl` only; it now walks the
  syntax tree, and `source_rules.jl` forbids `export`/`public` in every other file. Mutants: a
  `public` in `system.jl` and a dropped export fail, a multi-line `export` passes.
- Non-finite parameters of `HarmonicTrap`, `HarmonicPair`, `OpticalLattice` and a negative
  `rtol` of `ContactInteraction2D` are rejected; before, `HarmonicTrap(NaN)` silently
  rejected every move.
- A `FreeSpace` workload (new golden files recorded; the existing ones unchanged), and a test
  that the workloads cover every exported potential, interaction, move and measurement.
- Docs: T9 records the retained `stats` field contract (closed set); `pair_distribution`
  states it is conditioned on r < rmax; `move_size` states the M - 1 clamp; only
  `CenterOfMass` and `Reshape` tune.
- Evidence: suite 190/190, quality, strict (golden: existing files bit-identical), `make trim`
  0 errors, `make trim-exe` PASS.

## Round 14: fresh full scan and convergence check

An independent scan of the whole codebase against the acceptance criteria found no sampling
bug, no cycle, no new duplicate and no setup-only dependency on the hot path, and verified
every retained item's reason. Fixed:

- The single-writer rule (ADR 0005) was claimed as gated but was not: a write to `s.r` from
  `moves.jl` passed every gate. `source_rules.jl` now rejects, outside `system.jl`,
  assignments to the configuration fields (indexed, broadcast, through views, tuple swaps),
  aliasing bindings and `!` calls receiving them. Six mutants (direct write, tuple swap, alias
  and write, `levy_bridge!` on a view, `@view` broadcast, aliased swap of `next`) all fail.
- The workload coverage test derives the measurement types from the methods of `measure!`.
- `PairCorrelation(s)` reuses `check_measurement`.
- `pair_action_derivative` is checked against a finite difference in τ for every interaction
  whose `check_interaction` accepts any τ.
- Docs: `pruning.jl` owns the queries, not the bounds; `initialise_paths!` is a writer; ADRs
  0002 and 0012 say what a new move touches; the top-level README no longer lists gates.
  `audit.md` records the Julia version in the workflows and the rules held by review.
- The Benchmark workflow compares each PR with its base, so stacked PRs are benchmarked.
- Evidence: suite 195/195, quality, strict (golden unchanged), `make trim` 0 errors,
  `make trim-exe` PASS; PR #13 CI 16/16.

- New gate `test/quality/public_api.jl`: tests, workloads, examples and benchmarks import or
  qualify only exported or `public` names (mutants: a private import, a private qualified
  access, a private `import` in the workloads all fail). AGENTS.md points at `make gates`
  instead of repeating the gate list.

- The scan's re-verification found three remaining holes, now closed and each verified by
  its mutant: property destructuring (`(; r) = s`) in the single-writer check, and `as`
  aliases and dotted imports (`import PIMC.x`) in `public_api.jl`. A view bound to a local
  name and written later stays beyond a syntax check (ADR 0005); `check_invariants` catches it
  when it leaves a cache stale.

- `public_api.jl` also rejects reads of package struct fields in clients (`c.step`, `s.N` in a
  test fail; none exist today).

- Seeds are stored as `Int128`, so negative seeds stay valid with the same stream; the list
  of deliberate public API changes, each a correction, is in `audit.md`.

Verdict of the independent scan after these fixes: every acceptance criterion holds; the last
open item (swap and alias writes) is fixed and verified by its six mutants.

## Round 15: one source for τ and λ

`ContactInteraction2D(g0; rmax, ngrid, rtol)` specifies the interaction by its physics and
numerics only. The `System` constructor calls the public hook
`prepare_interaction(U, dim, τ, λ)`, which validates an interaction for the system and
returns what the sampler evaluates; for the contact interaction it tabulates a
`ContactPropagator2D` for the system's own τ and λ. Preparing once and passing the
propagator to several systems shares the table; preparing a propagator checks that τ and λ
match. `check_interaction` is gone. Golden chains are bit-identical (the table is built from
the same τ and λ). Evidence: suite 199/199, quality, strict, `make trim` 0 errors,
`make trim-exe` PASS.

## Round 16: derivations and their validation

`docs/derivations.md` derives every formula the sampler relies on from the thesis: the
target distribution and the minimum-image condition with its actual margins in the test
suite, Metropolis–Hastings with path-wise detailed balance and the move mixture, the Lévy
bridge (conditional Gaussian and telescoping product), `CenterOfMass`, `Reshape`, `Swap`
(including the Σ(n₁; X)/Σ(n₁; X′) factor the thesis omits), pruning, the thermodynamic and
virial estimators (the latter exact at finite M for a confined primitive action) and the
contact propagator's τ derivative. Each result names its validating test.

New validation: `test/moves/detailed_balance.jl` checks the sampled bridge means and full
covariance and runs `Reshape` and `CenterOfMass` dominating the chain against exact
finite-M results; `detailed_balance_swap.jl` does the same for `Swap` with and without a
pair interaction. A coverage check fails for an exported move without a case. Mutants:
dropping Σ/Σ′ (exchange 0.411 ± 0.003 against 0.394), using the unconditioned bridge
variance (56 failures), and dropping the `CenterOfMass` pair term (energy 8.56 against 4.92)
all fail.

## Round 17: bounds arguments for `@inbounds`

Removing every `@inbounds` from `src/` slowed the moves and sweeps by 10 to 90 %, so all
sites stay. Four could be reached out of range through public API: `BinningAccumulator`'s
default constructor accepted vectors of any length, `OpticalLattice` and
`ContactPropagator2D` accepted tables of mismatched shape, `potential(::OpticalLattice, x)`
read `x[2]` unchecked, and `levy_bridge!` read column 0 of an empty bridge. Inner
constructors now fix those shapes, the lattice reads its two coordinates checked, and the
bridge requires its two end points. Internal helpers that take a bead window or a particle
from their caller check it once at entry (`check_window`, `checkbounds`), so every argument
is local; `successor` and `chain_bead` propagate the caller's `@inbounds` instead of
eliding their own check. Every remaining site carries a `# bounds:` comment and
`source_rules.jl` fails without one. On identical states the entry checks cost nothing
measurable (run-to-run spread on this machine is up to 1.8×; sweeps within 6 % of the
baseline). Golden chains are bit-identical.

The benchmark job had failed since round 15: the AirspeedVelocity action freezes one script
for every revision, and the head's script used the new contact API on a base without it. The
workflow now calls `benchpkg` once per revision with that revision's own script and merges
the results with `benchpkgtable`, so breaking API changes stay comparable with their base.

## Round 18: canonical worm algorithm (PR on branch `worm`)

The canonical worm algorithm of the thesis (Open/Close, Advance/Recede, worm Swap) is
derived in docs/derivations.md §12 and implemented in the existing configuration (ADR 0014):
a `Worm(head, slice, gap)` in `System`, `gap == 0` for the Z sector, absent beads kept in
storage so N is fixed. Complementary updates are single moves (`OpenClose`,
`AdvanceRecede`); `WormSwap` reconnects the head. Pair sums skip absent links. The driver
skips moves that do not act in the current sector and measures in the Z sector only. The
G-sector constant is a dimensionless sector weight, tuned during thermalisation.

Validation against exact finite-M results: the Z-sector energy of one trapped particle with
`OpenClose` or `AdvanceRecede` dominating (the thesis's biased case), the exact G-sector
probability from open-chain determinants (checked by two analytic routes), and the exchange
probability and energy of two bosons whose permutation changes only through `WormSwap`, with
and without a pair interaction. Four mutants fail the tests. Pruned and unpruned worm chains
are bit-identical. A finding along the way: the open ratio has infinite variance for small
gaps, so G sojourns are heavy-tailed and a single chain's binning error of the G fraction is
unreliable; the test uses independent replicas. Existing golden chains are unchanged; the
new `worm_N4_M16` workload has new golden files. An independent review found no
detailed-balance or bookkeeping defect; `run!` and `thermalise!` now reject a run in which
no selectable move acts in the current sector (before, it silently changed nothing), and
`check_invariants` requires a closed configuration to record no worm head. A lone move
remains a valid kernel in its own sector; the allocation proof and the benchmarks start
each lone move in that sector.

## Round 19: benchmark history (PR on branch `benchmark-tracking`)

Every push to `main` runs `benchmark/benchmarks.jl` and appends the minimum time of each
benchmark to `benchmark/data.js` on `gh-pages`, charted at
https://oameye.github.io/PIMC.jl/benchmark/ (github-action-benchmark, as in
SecondQuantizedAlgebra.jl). Pull requests keep the AirspeedVelocity base-to-head comparison,
which runs each revision's own script; a comparison against the history of `main` would
mislead for stacked PRs and API changes. Alerts at 130 % comment on the commit and never fail.
The PR table reports time and memory with the head/base ratio.

The suite follows the layout of SecondQuantizedAlgebra.jl: category / scenario / parameter, one
file per category (`Moves`, `Sweeps`, `Measurements`, `Scaling`, `Kernels`, `Setup`), tuned
and reported as minimum estimates. New are the scaling series in N (an infinite-range pair
interaction against a pruned finite-range one) and in M, the primitive kernels and the
propagator-table setup cost. `make benchmark` saves each run under `benchmark/results/` with its
time and commit and prints the ratio to the previous run.

## Round 20: gates rest on packages

The four gates written as syntax walks over the source (`source_rules.jl`, `layering.jl`,
`dependencies.jl`, `public_api.jl`) and the hand-written field check are gone. A gate now
exists only where a maintained package performs the check:

- concrete fields: CheckConcreteStructs `all_concrete(PIMC)`;
- setup-only dependencies off the sampling path: `StrictMode.reach_report` on the optimised
  call graph of every workload (`test/strict/reach.jl`), with the propagator setup as the
  positive control. It reads what the compiler resolved, where the old gate matched names.

The house rules of AGENTS.md that no package checks (no `Union`, enums over symbols, explicit
`rng`, no printing, `# bounds:` comments, the single writer, the include order, the module
map, public API in tests) are review rules.

## Remaining

G-sector mixing (#16), the grand-canonical worm (#17) and G-sector estimators (#18).
The truth of each `# bounds:` argument is a review item (`audit.md`).
