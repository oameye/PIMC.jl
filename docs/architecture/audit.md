# Architecture audit

State of every audited area on branch `next` (round 12), what holds it, and what is left.
"Gate" names the automated check that keeps the result from regressing.

| Area | Finding | Gate |
|---|---|---|
| Numerical algorithms, domain model | One implementation per concept: minimum-image distance (`squared_distance`), pair-link geometry (`link_geometry`), free-particle bridge (`levy_bridge!` via `propose_bridge!`), log-sum-exp (`shifted_total`), largest distance to a centre (`max_distance`, for worldline and window bounds). Every move states its acceptance next to its code and is tested against exact finite-M results. | golden (chains), scenario tests, `interface.jl` |
| Public API, data contracts | Exports and `public` declarations in `PIMC.jl` only; every public name documented; extension interface (potentials, interactions) documented per function with a contract test over every package type. `positions(s)` is a read-only view (ADR 0013). | Aqua plus `Docs.undocumented_names`, ExplicitImports, `interface.jl`, TrimTrace |
| State management, data flow | Configuration (`r`, `pot`, `radius`, `next`) written only by `initialise_paths!`, `write_chain!`, `shift_worldline!`, `exchange_tails!`, `refresh_bounds!` in `system.jl`; read by moves and measurements. Moves and measurements never call each other; the driver in `run.jl` connects them. | `invariants.jl` after every step, source rules (single writer), `layering.jl` |
| Caching, preallocated buffers | Two caches (`pot`, `radius`), both verified bit for bit by `check_invariants`. Scratch buffers in one `Workspace` per system (ADR 0006); measurement buffers sized at construction and checked against the system by `run!`. No allocation in steady state. | `invariants.jl`, `compatibility.jl`, allocations |
| Configuration, parameters | No configuration files or environment variables. Problem data are runtime fields of `System` (ADR 0001). Named policy constants: `TUNE_EVERY` (tuning window), `NLEVELS` and `MIN_BLOCKS` (blocking), `PLACEMENT_ATTEMPTS` (initial paths). Tuning targets and factors live in each move's `tune!` and are stated in its docstring. Single-use numerical tolerances stay literal beside the comment that justifies them: the pruning margin 1e-9, the contact compatibility tolerance 1e-12, the quadrature split 1e6 and absolute tolerance 1e-4, the smallest step 1e-3 L. | source rules (no mutable globals, literal constants only) |
| Error handling, input validation | Invalid input (non-finite or out-of-range parameters) raises `ArgumentError` at construction or at the start of `thermalise!`/`run!`: `System`, potentials, interactions, moves, measurements, step counts, weights, measurement and system compatibility. Inside `thermalise!` and `run!` the sampling loop does not throw; `measure!` called directly on a mismatched system may raise `BoundsError`. Results read before any sample throw. `check_invariants` raises `ErrorException` on a corrupted configuration. No retries: there is nothing external to retry. | `construction.jl`, `compatibility.jl`, `virial.jl` |
| Logging, diagnostics | No logging or printing in `src/`, which keeps it trimmable. Diagnostics are return values: `estimate`, `acceptance_ratio`, `attempts`, `move_size`, `rng_seed`, `check_invariants`. | source rules |
| Naming, directory structure, module boundaries | One module; nine files in dependency order, each with one responsibility (README module map). Ordinary tests are grouped as `system/`, `moves/`, `measurements/` and `scenarios/`; static gates in `test/quality/` and `test/strict/`. | `layering.jl` |
| Utility functions, shared infrastructure | Shared code: `geometry.jl` (box arithmetic), `accumulator.jl` (blocking), `test/helpers/` (exact references, scenario drivers, the source tree for the syntax gates), `workloads/` (one corpus for JET, inference, allocations, golden, trim and benchmarks). The duplicates found and their resolution are listed below. | review; workloads feed every gate |
| Optional and setup-only dependencies | QuadGK and SpecialFunctions are used only to tabulate the contact propagator at construction; EnumX only at definition time. The sampler depends on Base and Random. The gate follows calls by name and treats `Base` methods and callable objects as reachable, so implicit calls are covered. | `dependencies.jl` |
| Testing, build, toolchain | Gate commands and gate lists live only in the Makefile; the Quality, TrimTrace and Juliac workflows call `make` and read the matrix from `make gates`. Tool versions (Runic, TrimTrace, JuliaC) are pinned there. `public_api.jl` checks that tests, workloads, examples and benchmarks import or qualify only public names and read no field of a package struct. `source_rules.jl` requires a `# bounds:` justification on every `@inbounds`; whether the stated argument is true remains a review item, kept small by resting each one on `eachindex`, a constructor-fixed shape or an entry check. The detailed-balance derivations are written out in `docs/derivations.md` and validated per move by `test/moves/detailed_balance*.jl` (each move dominating the chain against exact finite-M results; dropping the Σ/Σ′ factor of `Swap`, a wrong bridge variance or the pair term of `CenterOfMass` fails them). CI.yml still runs the ordinary suite through `julia-runtest`, the standard action. Formatting by Runic. | `make gates`, Makefile empty-list guard |

## Register of duplicates and deviations

Every duplicate implementation and every deviation from AGENTS.md or from the documented
architecture found in rounds 1 to 12, with its final state. Task numbers refer to `tasks.md`.

### Duplicates

| Duplicate | Canonical implementation now | Task |
|---|---|---|
| minimum-image distance (five copies) | `squared_distance` | T1 |
| pair-link geometry (moves, energy) | `link_geometry` | T2 |
| successor of a bead written inline | `successor` | T3 |
| two `sample_bridge!`, Swap repeating the bridge end handling | `levy_bridge!` via `propose_bridge!` | T7 |
| log-sum-exp loops in Swap | `shifted_total` | T8 |
| per-move counters | `MoveStats` | T9 |
| `haspending`, `rmin`, `ngrid` beside the data they repeat | derived from the data | T17 |
| `contact_run` in two scenario files | `test/helpers/contact.jl` | T21 |
| gate lists and commands in Makefile and workflows | Makefile (`quality/%`, `strict/%`, `gates`) | T14, T22, T34 |
| largest distance to a centre | `max_distance` | T32 |
| finite-difference virial check; source-tree walking in the gates | `interface.jl`; `test/helpers/source.jl` | T33 |
| cycle walk in `CenterOfMass` and `PermutationCycles` | retained, see T35 | T35 |
| σ = 2λτ in three functions | retained, see T36 | T36 |
| pair-link action and its β derivative | retained: different functions of one geometry, which is shared (`link_geometry`) | |
| τ and λ in `ContactInteraction2D` and in `System` | removed: the interaction is specified by its physics (`ContactInteraction2D(g0; rmax)`) and `System` tabulates it for its own τ and λ through `prepare_interaction`; a shared `ContactPropagator2D` is checked against the system | T39 |
| Runic version in the Makefile and in the `runic-action` input | retained: the action does not call `make` | |
| Julia version `1.13` in each workflow's `setup-julia` and in `Project.toml` compat | retained: compat states the supported range, the workflows the patch line they test on; a composite setup action would add a file for one string, and `setup-julia`'s `min` would test 1.13.0 rather than the current 1.13 patch | |

### Deviations

| Deviation | Resolution | Task |
|---|---|---|
| configuration written from moves and the initialiser | single writers in `system.jl` | T5 |
| cache invariants checked only indirectly | `check_invariants` after every step | T6 |
| extension interface partly private | public and documented, contract test | T11, T12 |
| house rules enforced by review only | `source_rules.jl` | T13 |
| driver used a later file; layering undocumented | `run.jl`; `layering.jl` | T18 |
| out-of-bounds reads with a mismatched system | `check_measurement` | T19 |
| uneven validation | boundary checks everywhere | T20, T28 |
| live position array writable | read-only view | T23 |
| sampler decoupled from setup-only dependencies by inspection only | `dependencies.jl` | T24 |
| pruning contract weaker than its use | "either end" | T25 |
| error estimate below the naive error | floor | T26 |
| virial estimator on an unconfined system | `confining` | T27 |
| tests reading private fields | `move_size` | T29 |
| unseeded runs not reproducible | `rng_seed` | T30 |
| inconsistent argument order (λ, τ) | (τ, λ) everywhere | T31 |
| module map out of step with the exports | module-map check in `layering.jl` | round 12 |
| move scratch buffers in the shared `Workspace` | retained (ADR 0006) | T15 |

## Public API changes

The package has no release, and the maintainer's policy is that breaking changes are welcome
whenever they give a better API: no compatibility shims are kept, callers are migrated and
the old form is deleted. `main` still carries the thesis code, whose API (`System(V; dV, T)`,
`Update`, `ZMeasurement`, `levy!`) the revival replaced in PR #7. The table lists the breaking
changes made to names the revival introduced, so users of the branch can follow them.
Numerical results are preserved: the golden chains are bit-identical across them.

| Change | Round | Reason |
|---|---|---|
| `positions(s)` returns a read-only view instead of the live array | 10 | writing through it silently invalidated the potential cache and the bounds (ADR 0013) |
| `VirialEnergy()` removed; `VirialEnergy(s)` checks the system | 5 | an unsupported interaction was detected on every sample instead of once |
| `VirialEnergy(s)` throws for an unconfined potential | 12 | the virial estimator is wrong without confinement |
| `levy_bridge!(rng, bridge, L, τ, λ)` (was λ, τ) | 12 | one argument order across the kernels; the bridge depends on λτ only, so a caller using the old order still gets correct numbers |
| `Reshape(1)`, `Swap(1)` and invalid parameters throw | 6, 12, 13 | they were silently widened or produced NaN chains |
| `ContactInteraction2D(g0; rmax)` without τ and λ; `check_interaction` replaced by `prepare_interaction`, which also builds `ContactPropagator2D` | 15 | τ and λ have one source, the `System`; the table can no longer disagree with the system |
| `BinningAccumulator`, `OpticalLattice` and `ContactPropagator2D` constructors check the shapes they rely on; `levy_bridge!` needs two columns | 17 | unchecked indexing relied on them (`# bounds:` arguments) |
| Additions: `OpenClose`, `AdvanceRecede`, `WormSwap`, `sector_weight`, `Sector`, `sector` | 18 | canonical worm algorithm (ADR 0014); not breaking |
| results read before any sample throw | 12 | they returned NaN or an empty normalisation |

Seeds keep their full range: every integer that was a valid seed before is valid and gives the
same stream (stored as `Int128`).

## Deliberately retained

- `System` stores `dim`, `N`, `M` beside `r`: immutable after construction, read in every
  loop; deriving them from `size(r)` would add calls without removing a source of truth that
  can diverge.
- `ContactInteraction2D` stores `a2` and `rmax2` beside `a` and the table: squared forms used
  by the hot-path range tests, computed once at construction.
- `Density` stores `dim`, `L`, `M` of its system: `density(d)` normalises without a system,
  and `run!` checks them against the system measured.
- One `Workspace` per system (ADR 0006).

## Not applicable

UI and design system, network APIs, persistence, authentication and permissions, retries:
the package is a numerical library without any of them.
