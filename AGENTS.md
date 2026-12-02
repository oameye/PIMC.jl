# AGENTS.md — PIMC.jl

PIMC.jl is a continuous-space path integral Monte Carlo package for bosons at finite temperature (thesis: arXiv:2406.03959). Priorities, in order: unbiased sampling (detailed balance, correct estimators), high steady-state throughput, trimmability under `juliac --trim=safe`, low first-use latency, and a small readable codebase. Speed and trimmability share one requirement: every hot-path call is resolved at compile time and nothing is boxed.

## Architecture

`docs/architecture/` holds the module map, state ownership, decision records (`decisions/`), the task pool and the governance log. Configuration state (`r`, `pot`, `radius`, `next`) is written only by the mutators in `src/system.jl`; `PIMC.check_invariants` verifies it.

Core rule: **problem data stays data.** Particle number, bead count, β, τ, box size, λ, coupling constants, step sizes and seeds are runtime values, never type parameters. Spatial dimension is the only bounded candidate for specialization, and only when measurement justifies it.

**Model choices are types.** Potentials, interaction propagators, update moves, measurements and estimators are concrete package-owned types. `System` is parameterised on its potential and interaction types. Arbitrary closures and `Function` fields are not accepted on hot paths; a user-defined potential subtypes the abstract potential type and implements its small interface, which is the one extension boundary.

The Monte Carlo path (proposal, action evaluation, accept/reject, nearest-neighbour bookkeeping, measurement accumulation) is concrete, unboxed, directly dispatched and allocation-free after warm-up. An update set is a tuple of concrete move types selected type-stably, never a vector of abstract moves.

Beads are stored column-major with the spatial coordinate fastest (`dim × M` per worldline), so one bead is one contiguous column.

Every random draw takes an explicit `rng`. Internal code uses a concrete `Xoshiro`; the global RNG is never used in `src/`.

Mutable buffers belong to one `System`/chain/task. Share only immutable setup products, such as a tabulated interaction propagator.

## Physics rules

- Every move satisfies detailed balance including proposal asymmetry and normalisation ratios (e.g. the Σ_old/Σ_new factor of a permutation move). State the acceptance formula next to its implementation, derive it in `docs/derivations.md`, and add a stationarity case for the move in `test/helpers/stationarity.jl` (the move dominating the chain, against an exact finite-M result); `test/moves/detailed_balance.jl` fails for an exported move without one.
- A truncated, rejected-and-redrawn or otherwise modified proposal needs the matching correction in the acceptance; otherwise reject outright.
- Adaptive step tuning runs only during thermalisation and is frozen during measurement.
- Every physics change is tested statistically against an exact finite-M (fixed-Trotter-step) result where one exists, not against the continuum limit.
- Error bars account for autocorrelation (binning or equivalent).

## Git policy

Agents may create commits, push branches, open pull requests, and close pull requests when useful for completing requested work. **Never merge a pull request unless the user explicitly authorizes that specific merge.** Keep commits scoped and reviewable and report exact branch/commit/PR state after mutations. No agent attribution in commits, PRs or changelogs.

## Development workflow

Use the Makefile:

```sh
make test       # ordinary suite in parallel (ParallelTestRunner)
make quality    # static contracts in test/quality/, one process per file (one: make quality/<name>)
make strict     # allocation proofs and golden run in test/strict/ (one: make strict/<name>)
make gates      # print the gate lists the CI matrix runs
make trim       # TrimTrace: public calls of the test suite under --trim=safe
make trim-exe   # juliac --trim=safe on examples/trim/main.jl, then run it
make benchmark  # runtime benchmarks (benchmark/benchmarks.jl SUITE)
make format     # Runic
make deps       # instantiate the workspace
make update     # update the workspace
```

Run affected test files while iterating (`julia --project=test test/runtests.jl <name>`); reserve complete suites for tranche completion. Test commands keep their logs, so diagnose the log instead of immediately rerunning a long suite.

## PR goal audit

Green CI is necessary but not sufficient. Before freezing or proposing any PR for merge, compare the final tree against its parent issue and original motivation.

- Restate the specific goal the PR is supposed to solve.
- Account for every relevant scope item and acceptance criterion as **done**, **already satisfied**, **deliberately retained**, or **explicitly deferred**.
- Verify that stated non-goals were not crossed accidentally.
- Search for residual instances of the problem instead of stopping after the first local fix.
- Give every deferred item a clear owning issue or later tranche.
- Record why any retained wrapper, boundary or duplicate-looking path is intentional rather than forgotten cleanup.
- Check that the final diff serves the stated goal without unrelated churn.

Only after this audit should correctness, quality, performance and trim evidence be used to freeze the exact tree.

## Coding rules

### Types and dispatch

- **No `Union` types in `src/`.** No Union fields, element types, arguments or return types, and no `missing` or `nothing` as data. Model absence with explicit state: a count, an enum, or a separate type.
- **Enums and types, not symbols.** Use scoped `EnumX` enums for finite semantic state and types for behaviour. Never use `Symbol` or `String` values for options or control flow.
- Struct fields are concrete. Parameterise instead of using abstract, `Any` or `Function` fields; no abstract-element containers such as `Vector{Worldline}`.
- Prefer concrete internal signatures. Use abstract types only at genuine public/extension boundaries.
- A return annotation states a contract. Do not use annotations or assertions to hide an upstream inference defect; fix the source.
- Keep `Val` internal and bounded.

### Performance

- Preallocate and mutate in hot loops; zero steady-state allocations where contracted.
- Keep keyword processing and input normalisation at API/setup boundaries, never inside the Monte Carlo loop.
- Follow column-major access and avoid accidental temporaries; use `@views` for non-copying slices.
- Use `@inbounds` only with a `# bounds:` comment, on the line or in the comment block above, stating why every index is in range. Rest the argument on `eachindex`/`axes`, on shapes fixed by a constructor, or on caller-supplied indices checked at function entry (`check_window`); never on what callers happen to pass. Keep it only where it measurably speeds up a hot loop.
- Never use `@fastmath` in acceptance ratios or estimators.
- Optimise measured end-to-end behaviour (sweeps per second at fixed statistical error), not isolated compiler aesthetics.

### API and structure

- Julia privacy is export/module based. Declare non-exported public names with `public`; do not use a leading underscore as a substitute for API design.
- One canonical representation per concept and shallow, descriptive control flow.
- Do not add wrapper layers or macros merely to reduce line count.
- Public defaults make the common path obvious; internal types do not leak into user vocabulary.

### Dependencies

- Hot-path code depends only on Base and stdlibs where a few lines suffice. Setup-only dependencies (QuadGK, SpecialFunctions) stay out of the hot path.
- Every new dependency justifies itself against binary size, load time and trim compatibility.

### Imports, formatting, comments

- Use explicit imports or qualified module access for implementation dependencies.
- Format Julia code with Runic before declaring a tranche complete.
- Comments and docstrings describe current physical or architectural reasons, never development history.
- A public docstring attaches directly to its definition; no comments or blank lines between them.
- No `println`, `@show` or string interpolation left in `src/` hot paths; they break trimming.

## Tests

Tests run via ParallelTestRunner and each test file is self-contained: it loads its own packages and includes the helpers it needs from `test/helpers/`, which the runner skips. Test folders mirror `src/` (`system/`, `moves/`, `measurements/`), plus `scenarios/` for end-to-end physics. Test files carry no `_test` suffix; a slow file is split along its testsets so the workers stay balanced.

The ordinary suite uses public API alone: exported names plus names declared `public` (gate 1e checks imports, qualified names and field reads). A primitive worth testing directly gets a sensible `public` declaration rather than a private test.

The static contracts are excluded from the ordinary suite, one file per kind of check. Every file in `test/quality/` (`make gates` lists them; `exemptions.jl` is shared data) runs as `julia --project=test test/quality/<file>.jl`. Every file in `test/strict/` (also listed by `make gates`) runs as `julia --project=test/strict test/strict/<file>.jl`, a separate environment outside the workspace because StrictModeTest requires an older JET than the test environment. The Makefile lists the gates from these directories and the CI matrix reads that list (`make gates`), so a new gate is a new file and nothing else. Golden results live in `test/golden/`; re-record them only for an intended change of the physics or of the random-draw order, and say so in the commit. The workloads in `workloads/` are the shared corpus that JET, the inference and allocation checks, the trim entry point and the benchmarks all read, so a new public feature gets a workload.

JET accepts runtime dispatch only at call sites listed in `test/quality/exemptions.jl`, each with its reason; an entry that no longer matches anything fails the check. Fix a new dispatch rather than adding an entry, and remove entries as their causes are fixed. Do not weaken one analyzer because another covers a nearby property.

## Quality gates

| # | Gate | Tool | Proves | Blocks CI |
|---|------|------|--------|-----------|
| 1 | Hygiene | Aqua, ExplicitImports, `JET.test_package`, `Docs.undocumented_names` | package-level cleanliness; every public name documented | yes |
| 1b | Source rules | `test/quality/source_rules.jl`, a syntax walk over `src/` | no `Union`, `Symbol`, `Nothing` or `missing`; every `rand`/`randn` takes a generator; no printing, `@fastmath` or mutable globals; every `@inbounds` carries a `# bounds:` justification | yes |
| 1c | Layering and module map | `test/quality/layering.jl` | every file of `src/` uses only names defined in itself or earlier includes; moves and measurements are independent; the module map in `docs/architecture/README.md` lists every public name under its owning file | yes |
| 1d | Dependency reach | `test/quality/dependencies.jl` | no function reachable from the sampler's entry points uses a setup-only dependency (QuadGK, SpecialFunctions) | yes |
| 1e | Public API of clients | `test/quality/public_api.jl` | tests, workloads, examples and benchmarks import or qualify only exported or `public` names and read no field of a package struct | yes |
| 2 | Concrete fields | `test/quality/concrete_types.jl` over all package structs | no abstract, `Function` or `Union` fields | yes |
| 3 | Type stability | JET `@test_opt`/`@test_call` over `workloads/` (each move, each measurement, one sweep) with `exemptions.jl` | no runtime dispatch on hot paths | yes |
| 4 | Allocations | StrictModeTest `@test_noalloc` (AllocCheck) in `test/strict` on `levy_bridge!`, every action term, each move alone, each measurement and a full sweep of every workload | steady-state MC allocates nothing | yes, exact compat pin |
| 5 | Trim, public API | TrimTrace `record_and_check` on 1.13 | every public call the tests make builds under `--trim=safe` | yes |
| 6 | Trim, end to end | `juliac --trim=safe` on `examples/trim/main.jl`; run it and check the energy against its error bar | the real program compiles and gives correct physics | yes |
| 7 | Reproducibility | explicit `Xoshiro`, StrictMode `@golden` on a short seeded run of every workload (`test/golden/`) | pure refactors are bit-identical | yes; re-record only for intended physics changes |
| 8 | Performance | AirspeedVelocity on PRs (job summary); github-action-benchmark history of `main` on gh-pages (`/benchmark/`); BenchmarkTools locally (`make benchmark`) | no speed regressions | no, report only |
| 9 | Formatting | Runic | one style | yes |

The statistical scenario tests remain the correctness gate; gate 7 cannot cover optimisation rewrites that change the order of random draws.

Deliberately not used: DispatchDoctor (gate 3 covers it at a fraction of the CI time), TrimCheck and the StrictMode trim proof (broken on Julia 1.13.2), JET `@report_trim` as a gate (misses real failures; fine as a local check), TypeContracts (a closed set of move types makes it unnecessary), JETLS check (no 1.13 support yet), StaticCompiler.jl (replaced by JuliaC).
