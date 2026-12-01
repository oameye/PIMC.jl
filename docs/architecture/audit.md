# Architecture audit

State of every audited area on branch `next` (round 11), what holds it, and what is left.
"Gate" names the automated check that keeps the result from regressing.

| Area | Finding | Gate |
|---|---|---|
| Numerical algorithms, domain model | One implementation per concept: minimum-image distance (`squared_distance`), pair-link geometry (`link_geometry`), free-particle bridge (`levy_bridge!` via `propose_bridge!`), log-sum-exp (`shifted_total`), worldline bound (`worldline_bound`). Every move states its acceptance next to its code and is tested against exact finite-M results. | golden (chains), scenario tests, `interface.jl` |
| Public API, data contracts | Exports and `public` declarations in `PIMC.jl` only; every public name documented; extension interface (potentials, interactions) documented per function with a contract test over every package type. `positions(s)` is a read-only view (ADR 0013). | Aqua plus `Docs.undocumented_names`, ExplicitImports, `interface.jl`, TrimTrace |
| State management, data flow | Configuration (`r`, `pot`, `radius`, `next`) written only by `write_chain!`, `shift_worldline!`, `exchange_tails!`, `refresh_bounds!` in `system.jl`; read by moves and measurements. Moves and measurements never call each other; the driver in `run.jl` connects them. | `invariants.jl` after every step, `layering.jl` |
| Caching, preallocated buffers | Two caches (`pot`, `radius`), both verified bit for bit by `check_invariants`. Scratch buffers in one `Workspace` per system (ADR 0006); measurement buffers sized at construction and checked against the system by `run!`. No allocation in steady state. | `invariants.jl`, `compatibility.jl`, allocations |
| Configuration, parameters | No configuration files or environment variables. Problem data are runtime fields of `System` (ADR 0001). Two internal constants: `TUNE_EVERY` (tuning window) and `NLEVELS` (blocking depth); tuning targets live in each move's `tune!` and its docstring. | source rules (no mutable globals, literal constants only) |
| Error handling, input validation | Invalid input raises `ArgumentError` at construction or at the start of `thermalise!`/`run!`: `System`, potentials, interactions, moves, measurements, step counts, weights, measurement and system compatibility. The sampling loop does not throw; `check_invariants` raises `ErrorException` on a corrupted configuration. No retries: there is nothing external to retry. | `construction.jl`, `compatibility.jl`, `virial.jl` |
| Logging, diagnostics | No logging or printing in `src/`, which keeps it trimmable. Diagnostics are return values: `estimate`, `acceptance_ratio`, `attempts`, `check_invariants`. | source rules |
| Naming, directory structure, module boundaries | One module; nine files in dependency order, each with one responsibility (README module map). Tests mirror `src/`; static gates in `test/quality/` and `test/strict/`. | `layering.jl` |
| Utility functions, shared infrastructure | Shared code: `geometry.jl` (box arithmetic), `accumulator.jl` (blocking), `test/helpers/` (exact references, scenario drivers), `workloads/` (one corpus for JET, inference, allocations, golden, trim and benchmarks). No duplicated helper remains. | review; workloads feed every gate |
| Optional and setup-only dependencies | QuadGK and SpecialFunctions are used only to tabulate the contact propagator at construction; EnumX only at definition time. The sampler depends on Base and Random. The gate follows calls by name and treats `Base` methods and callable objects as reachable, so implicit calls are covered. | `dependencies.jl` |
| Testing, build, toolchain | Gate commands live only in the Makefile; CI calls `make`. Gate lists are the files in `test/quality/` and `test/strict/`. Formatting by Runic. | Quality workflow listing job, Makefile empty-list guard |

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
