# AGENTS.md: PathIntegralMonteCarlo.jl

PathIntegralMonteCarlo.jl is a continuous-space path integral Monte Carlo package for bosons at finite temperature (thesis: arXiv:2406.03959). Priorities, in order: unbiased sampling (detailed balance, correct estimators), high steady-state throughput, trimmability under `juliac --trim=safe`, and a small readable codebase. Speed and trimmability share one requirement: every hot-path call is resolved at compile time and nothing is boxed.

This file states rules, not a map. Where things live is read from the repository; decisions and their reasons are in the architecture decision records.

## Engineering principles

Assume the package starts today with every real requirement known, decide what the code should ideally look like, and converge on it by small verified steps.

- **Single source of truth.** Every definition, parameter, piece of state and standard has one authoritative place. State has one owner and is written only through that owner's functions.
- **One canonical implementation.** One implementation per meaning and responsibility. No parallel implementations, duplicated logic, temporary patches or compatibility layers.
- **Deep modules.** Hide complexity behind a small stable interface. No forwarding layers, no wrappers that only rename, no abstraction that leaks what it wraps.
- **High cohesion, low coupling.** Each module has one responsibility and a dependency direction. No cycles, no cross-layer access, no shared mutable state.
- **Locality of change.** Changing one domain concept touches one logical place. A change that forces synchronised edits across unrelated files is a design defect to fix first.
- **Deletion over accumulation.** When a new standard lands, migrate every caller and delete the old one in the same change. Old and new never coexist, and breaking changes need no deprecation.
- **Enforced by machine.** A standard worth keeping is checked by the type system or a gate, so that removed disorder cannot return.
- **Deletion test.** For every abstraction: if it were deleted, would complexity disappear or spread to its callers? Keep it only in the second case.

Do not over-abstract, move code without value, trade readability for line count, or merge concepts with different meanings for the sake of uniformity.

## Physics rules

- Every move satisfies detailed balance including proposal asymmetry and normalisation ratios, or global balance for lifted kernels (such as `EventChainDisplace` and non-reversible DEO `Tempering`). State the acceptance or event formula next to its implementation, derive it in the derivations document, and test the move's stationarity with the move dominating the chain against an exact finite-M result.
- A truncated, rejected-and-redrawn or otherwise modified proposal needs the matching correction in the acceptance; otherwise reject outright.
- Adaptive step tuning runs only during thermalisation and is frozen during measurement.
- Every physics change is tested statistically against an exact finite-M (fixed-Trotter-step) result where one exists, not against the continuum limit.
- Error bars account for autocorrelation.
- Never use `@fastmath` in acceptance ratios or estimators.
- Physics correctness outranks speed and tidiness.

## Design rules

- **Problem data stays data.** Particle number, bead count, β, τ, box size, λ, coupling constants, step sizes, lattice parameters and seeds are runtime values, never type parameters or enum cases. Spatial dimension is the only candidate for specialisation, and only when measurement justifies it.
- **Model choices are types.** Potentials, interactions, moves and observables are concrete types, and collections of them are tuples, never vectors of an abstract type.
- **The Monte Carlo path is static.** Proposal, action evaluation, accept/reject and observable accumulation are concrete, directly dispatched and allocation-free after warm-up. Keyword processing and input validation happen at the API boundary, never inside the loop.
- **Explicit randomness.** Every random draw takes the generator of its system. The global generator is never used in package code.
- **Buffers have one owner.** Mutable buffers belong to one system. Share only immutable setup products.
- **Errors at the boundary.** Invalid input throws an `ArgumentError` where it enters. Code inside the loop does not throw for conditions the boundary can rule out.

## API rules

- **Breaking changes are free for now.** The package has no release and no users to migrate. Any change to the public API that improves it is allowed: rename, remove or reshape without deprecation, alias or compatibility layer, and migrate every caller in the same change.
- **Export only what a user types.** A name is exported when a user needs it to set up, run or read a simulation. Abstract types, helpers and building blocks are not exported.
- **`public` marks the extension interface.** A non-exported name that users may rely on, such as a function to implement for a new potential, is declared `public`. Everything else is internal and may change.
- No leading underscore as a substitute for API design.
- **Names come from the physics.** Use the vocabulary of the thesis and the literature (worldline, bead, time slice, link, sector, observable, estimator). Moves are verbs. One verb has one meaning across all types.
- **Uniform construction.** Types of one kind are built the same way and read the same way. Numbers that tune a call are keywords, not positions.
- **No parallel arguments.** A value that belongs to an object is a field of that object, not an entry in a second collection that must stay aligned.
- Every exported or public name has a docstring that states its contract.

## Coding rules

- **No `Union` types in package code.** No Union fields, element types, arguments or return types, and no `missing` or `nothing` as data. Model absence with explicit state: a count, an enum, or a separate type.
- **Enums and types, not symbols.** Use scoped enums for finite semantic state and types for behaviour. Never use `Symbol` or `String` values for options or control flow.
- **Struct fields are concrete.** Parameterise instead of using abstract, `Any` or `Function` fields; no abstract-element containers.
- A return annotation states a contract. Do not use annotations or assertions to hide an upstream inference defect; fix the source.
- Use `@inbounds` only with a `# bounds:` comment stating why every index is in range. Rest the argument on `eachindex`/`axes`, on shapes fixed by a constructor, or on indices checked at function entry; never on what callers happen to pass. Keep it only where it measurably speeds up a hot loop.
- Optimise measured end-to-end behaviour (sweeps per second at fixed statistical error), not isolated compiler aesthetics. Measure allocations and type stability; never guess.
- Hot-path code depends only on Base and standard libraries. Every new dependency justifies itself against binary size, load time and trim compatibility.
- No printing or logging to global streams in package code; it breaks trimming. State I/O writes only to an `IO` the caller passes.
- Do not add wrapper layers or macros merely to reduce line count.
- Comments and docstrings describe current physical or architectural reasons, never development history.

## Tests and gates

- Tests, examples and benchmarks use the public API alone: exported names plus names declared `public`, and no field of a package struct. A primitive worth testing directly gets a `public` declaration rather than a private test.
- Each test file is self-contained and can run alone.
- A new public feature is added to the shared workloads, so that the inference, allocation, reproducibility and trim checks cover it without further work.
- **Benchmarks have three levels**: category, scenario, parameter. Every benchmark sits at exactly that depth, so reports and the tracked history group the same way. A change made for speed adds or names the benchmark that shows it.
- **One benchmark per code path.** A new feature adds a benchmark only for a new code path: a move, an observable, an interaction family or a prepared table. Pull requests and the tracker run the same suite with the same settings.
- **The speed headline is efficiency**: the wall time to a target error, as steps to the target times time per step. A speed claim states its effect on it.
- **A gate exists only where a maintained package performs the check**, and only when no other gate proves the same property. A rule that no package checks is a review rule, not a hand-written source walk.
- Recorded reference results are re-recorded only for an intended change of the physics or of the random-draw order, stated in the commit. A pure refactor leaves them bit-identical.
- **Remote CI is the final gate.** Do not wait on it to report back. Locally run only the quick tests and benchmarks that touch the change, never the full suite. Use the Makefile targets, and diagnose a CI failure from its log before rerunning a long suite.
- **Tests and benchmarks are added on demand.** Add one only when the issue or feature requires it, not by default.

## Git policy

Agents may create commits, push branches, open pull requests, and close pull requests when useful for completing requested work. **Never merge a pull request unless the user explicitly authorizes that specific merge.** Keep commits scoped and reviewable and report exact branch/commit/PR state after mutations. No agent attribution in commits, PRs, issues or changelogs.

Before proposing a PR for merge, restate the goal it serves, account for every scope item as done, retained or deferred, and give every deferred item an owning issue. Green CI is necessary, not sufficient.

A design decision with real alternatives is recorded as an architecture decision record: context, decision, what was not adopted and why.
