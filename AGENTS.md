# AGENTS.md — PIMC.jl

PIMC.jl is a continuous-space path integral Monte Carlo package for bosons at finite temperature (thesis: arXiv:2406.03959). Priorities, in order: unbiased sampling (detailed balance, correct estimators), high steady-state throughput, trimmability under `juliac --trim=safe`, and a small readable codebase. Speed and trimmability share one requirement: every hot-path call is resolved at compile time and nothing is boxed.

## Architecture

`docs/architecture/` holds the module map, the state ownership table and the decision records (`decisions/`). Configuration state (`r`, `pot`, `radius`, `next`, `worm`) is written only by the mutators in `src/system.jl`; `PIMC.check_invariants` verifies it. The include order of `src/PIMC.jl` is the dependency order, and moves and measurements use none of each other's names.

**Problem data stays data.** Particle number, bead count, β, τ, box size, λ, coupling constants, step sizes and seeds are runtime values, never type parameters. Spatial dimension is the only candidate for specialization, and only when measurement justifies it.

**Model choices are types.** Potentials, interaction propagators, moves and measurements are concrete package-owned types, and `System` is parameterised on its potential and interaction. A user-defined potential subtypes the abstract potential type and implements its small interface, which is the one extension boundary. An update set is a tuple of concrete move types, never a vector of abstract moves.

**The Monte Carlo path is static.** Proposal, action evaluation, accept/reject, pair pruning and measurement accumulation are concrete, directly dispatched and allocation-free after warm-up. Keyword processing and input validation happen at the API boundary, never inside the loop.

Beads are stored column-major with the spatial coordinate fastest, so one bead is one contiguous column.

Every random draw takes the explicit `Xoshiro` of its `System`; the global RNG is never used in `src/`.

Mutable buffers belong to one `System`. Share only immutable setup products, such as a tabulated interaction propagator.

## Physics rules

- Every move satisfies detailed balance including proposal asymmetry and normalisation ratios (e.g. the Σ_old/Σ_new factor of a permutation move). State the acceptance formula next to its implementation, derive it in `docs/derivations.md`, and add a stationarity case for the move in `test/helpers/stationarity.jl` (the move dominating the chain, against an exact finite-M result); `test/moves/detailed_balance.jl` fails for an exported move without one.
- A truncated, rejected-and-redrawn or otherwise modified proposal needs the matching correction in the acceptance; otherwise reject outright.
- Adaptive step tuning runs only during thermalisation and is frozen during measurement.
- Every physics change is tested statistically against an exact finite-M (fixed-Trotter-step) result where one exists, not against the continuum limit.
- Error bars account for autocorrelation (binning or equivalent).
- Never use `@fastmath` in acceptance ratios or estimators.

## Git policy

Agents may create commits, push branches, open pull requests, and close pull requests when useful for completing requested work. **Never merge a pull request unless the user explicitly authorizes that specific merge.** Keep commits scoped and reviewable and report exact branch/commit/PR state after mutations. No agent attribution in commits, PRs or changelogs.

Before proposing a PR for merge, restate the goal it serves, account for every scope item as done, retained or deferred, and give every deferred item an owning issue. Green CI is necessary, not sufficient.

## Development workflow

Use the Makefile:

```sh
make test       # ordinary suite in parallel (ParallelTestRunner)
make quality    # static contracts in test/quality/, one process per file (one: make quality/<name>)
make strict     # allocation proofs and golden run in test/strict/ (one: make strict/<name>)
make gates      # print the gate lists the CI matrix runs
make trim       # TrimTrace: public calls of the test suite under --trim=safe
make trim-exe   # juliac --trim=safe on examples/trim/main.jl, then run it
make benchmark  # run the suite, save it under benchmark/results/, compare with the previous run
make format     # Runic
make deps       # instantiate the workspace
make update     # update the workspace
```

Run affected test files while iterating (`julia --project=test test/runtests.jl <name>`) and the complete suites before proposing a PR. Test commands keep their logs, so diagnose the log instead of immediately rerunning a long suite.

## Coding rules

- **No `Union` types in `src/`.** No Union fields, element types, arguments or return types, and no `missing` or `nothing` as data. Model absence with explicit state: a count, an enum, or a separate type.
- **Enums and types, not symbols.** Use scoped `EnumX` enums for finite semantic state and types for behaviour. Never use `Symbol` or `String` values for options or control flow.
- **Struct fields are concrete.** Parameterise instead of using abstract, `Any` or `Function` fields; no abstract-element containers.
- A return annotation states a contract. Do not use annotations or assertions to hide an upstream inference defect; fix the source.
- Use `@inbounds` only with a `# bounds:` comment, on the line or in the comment block above, stating why every index is in range. Rest the argument on `eachindex`/`axes`, on shapes fixed by a constructor, or on caller-supplied indices checked at function entry (`check_window`); never on what callers happen to pass. Keep it only where it measurably speeds up a hot loop.
- Optimise measured end-to-end behaviour (sweeps per second at fixed statistical error), not isolated compiler aesthetics.
- Declare non-exported public names with `public`, in `src/PIMC.jl` only; no leading underscore as a substitute for API design.
- One canonical representation per concept. Do not add wrapper layers or macros merely to reduce line count.
- Hot-path code depends only on Base and stdlibs. Setup-only dependencies (QuadGK, SpecialFunctions) stay out of the hot path, and every new dependency justifies itself against binary size, load time and trim compatibility.
- No printing or logging in `src/`; it breaks trimming.
- Comments and docstrings describe current physical or architectural reasons, never development history.

## Tests

Tests run via ParallelTestRunner and each test file is self-contained: it loads its own packages and includes the helpers it needs from `test/helpers/`, which the runner skips. Test folders mirror `src/` (`system/`, `moves/`, `measurements/`), plus `scenarios/` for end-to-end physics. Test files carry no `_test` suffix; a slow file is split along its testsets so the workers stay balanced.

Tests, workloads, examples and benchmarks use public API alone: exported names plus names declared `public`, and no field of a package struct. A primitive worth testing directly gets a `public` declaration rather than a private test.

The workloads in `workloads/` are the shared corpus that the inference and allocation checks, the golden runs, the trim entry point and the benchmarks all read, so a new public feature gets a workload.

## Quality gates

A gate is a file in `test/quality/` (environment `test/`) or `test/strict/` (its own environment, because StrictModeTest requires an older JET); the Makefile and the CI matrix read those directories, so a new gate is a new file and nothing else. **A gate exists only where a maintained package performs the check.** A rule above that no package checks is a review rule, not a hand-written source walk.

| CI job | Tool | Proves |
|---|---|---|
| `Julia 1.13` | the ordinary suite | the physics: every move and estimator against exact finite-M results |
| `Runic` | Runic | one style |
| `aqua` | Aqua, `Docs.undocumented_names` | package hygiene; every public name documented |
| `explicit_imports` | ExplicitImports | no implicit or stale imports, no access to non-public names of dependencies |
| `jet` | `JET.test_package` | no errors JET can find in the package |
| `concrete_types` | CheckConcreteStructs `all_concrete` | no abstractly typed struct fields |
| `inference` | JET `@test_opt`/`@test_call` over every workload | no runtime dispatch on the Monte Carlo path |
| `allocations` | StrictModeTest `@test_noalloc` (AllocCheck) on the kernels, each move alone, each measurement and a full sweep of every workload | steady-state sampling allocates nothing |
| `golden` | StrictMode `@golden` on a short seeded run of every workload | pure refactors are bit-identical |
| `Public API under --trim=safe` | TrimTrace (`make trim`) | every public call the tests make builds under `--trim=safe` |
| `juliac --trim=safe end to end` | JuliaC (`make trim-exe`) | `examples/trim/main.jl` compiles, runs and gives the right energy |
| `benchmark` (report only) | AirspeedVelocity on PRs; github-action-benchmark history of `main` at `/benchmark/` on gh-pages | speed and memory against the base |

`inference` accepts runtime dispatch only at call sites listed in `test/quality/exemptions.jl`, each with its reason; an entry that no longer matches anything fails the check. Fix a new dispatch rather than adding an entry.

Golden results live in `test/golden/`. Re-record them only for an intended change of the physics or of the random-draw order, and say so in the commit. They cannot cover a rewrite that changes the order of random draws; the statistical tests remain the correctness gate.

Tools considered and not used are recorded in `docs/architecture/decisions/0015-tools-not-used.md`.
