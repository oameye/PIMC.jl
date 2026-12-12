# 0093: Cluster array runs and adaptive replica allocation

Status: accepted

## Context

Production PIMC scans run across many parameter points (such as temperature, box size, or
chemical potential) on shared clusters with fixed wall-clock limits and job arrays (#144,
items 4 and 7). Two operational problems arise on top of versioned state files (ADR 0091):

1. **Resumable cluster array tasks.** Each array task runs one independent replica seeded
   with `replica_seed(base_seed, task_id)`, must checkpoint atomically at regular intervals,
   must exit cleanly before the scheduler's hard wall-time kill, and must merge offline with
   all other tasks via `pool_state!` so that a run with interrupted tasks matches an
   uninterrupted run bit for bit.
2. **Adaptive allocation across a parameter grid.** Estimator variance varies by orders of
   magnitude across a parameter scan (for example, thermal energy fluctuations and kinetic
   estimator variance grow strongly at high temperature, while low-temperature points require
   more time slices `M` per step). Uniform replica counts waste core-hours on points that
   have already converged far below the target error.

Both must obey PIMC.jl's constraints: zero new dependencies in `src/`, no CLI parsing,
logging, or scheduler wrappers in the core package, concrete types with no `Union` types,
full compatibility with `juliac --trim=safe`, and unbiased Monte Carlo statistics.

## Decision

### Core package vs `examples/cluster/`

Only three minimal, trim-safe, zero-dependency primitives belong in `src/`:

- **`Replicas(s, moves; count, offset = 0, executor = ThreadedEx())`** (`src/replicas.jl`):
  an optional non-negative `offset` keyword shifts replica indices to `offset + 1, ...,
  offset + count`, so subsequent adaptive batches draw strictly fresh `replica_seed`
  streams without overlapping earlier replicas.
- **`run_checkpointed!(path, s, moves, observables; total_steps, chunk_steps, every = 10,
  wall_seconds = Inf, completed_steps = 0) -> Int`** (`src/state_io.jl`): runs `measure!`
  in chunks of `chunk_steps` (validated to be a multiple of `every` so samples remain evenly
  spaced across checkpoint boundaries), writes an atomic checkpoint via `save_state` after
  each chunk, checks elapsed wall time via `Base.time_ns()`, and returns the completed step
  count as `Int`.
- **`next_allocation(errors, counts [, target | targets]; min_replicas = 2) -> Int`**
  (`src/adaptive.jl`): selects the grid point index `1:length(errors)` that should receive
  the next independent replica or batch, or returns `0` when a target is given and every
  point meets it (`errors[k] <= target`).

Everything specific to job schedulers, CLI flags, environment variables, directory layout,
and printed progress belongs in `examples/cluster/`:

- `examples/cluster/array_task.jl`: single array-task driver with checkpoint resume and
  wall-time guard.
- `examples/cluster/merge_tasks.jl`: offline merger of `state_<r>.bin` files via
  `pool_state!` in ascending task order.
- `examples/cluster/sge_array.sh`: SGE array-job template (`#$ -t 1-100`, `set -euo pipefail`,
  `trap` sentinel, and a soft wall-time margin below `h_rt`).
- `examples/cluster/adaptive_scan.jl`: runnable multi-temperature adaptive allocation driver.

### Adaptive allocation adds independent replicas rather than stopping chains early

ADR 0029 showed that stopping a single Markov chain as soon as its own estimated error drops
below a target introduces selection bias toward chains whose error happened to be
underestimated (and fails severely when `effective_samples` is small). In a parameter scan,
we avoid that mechanism entirely:

- Every replica runs for a **fixed**, pre-determined thermalisation and measurement step
  budget. No individual chain is ever stopped early on its own error.
- After a pilot batch of at least `min_replicas` (default 2) independent replicas at every
  grid point, `next_allocation` inspects the pooled error across completed replicas at each
  point (for example `max(estimate(o).error, replica_error(o))`) and assigns the next batch
  of fresh independent replicas (`Replicas(...; count = batch, offset = counts[k])`) to the
  point with the largest `errors[k] / targets[k]` (or largest `errors[k]`).
- Because every replica is an independent, fixed-length chain with a distinct
  `replica_seed`, pooling preserves exact unbiasedness at every grid point and provides an
  independent between-replica error check via `replica_error`.

### Measured savings

On the 5-point 2D harmonic-trap temperature scan in `test/system/cluster_adaptive.jl`
(`N = 2` bosons, `β ∈ [0.25, 0.5, 1.0, 2.0, 4.0]`, `M = [8, 8, 8, 16, 32]`, `20_000`
measurement steps per replica, target energy error `0.25`):

| `β` | `M` | Adaptive replicas | Pooled `E` | Error | Exact finite-`M` `E` |
| --- | --- | ---: | ---: | ---: | ---: |
| 0.25 | 8 | 64 | 15.7988 | 0.2435 | 15.9614 |
| 0.50 | 8 | 4 | 7.7421 | 0.2103 | 7.9462 |
| 1.00 | 8 | 2 | 4.1707 | 0.1483 | 4.0230 |
| 2.00 | 16 | 2 | 2.3989 | 0.0699 | 2.4197 |
| 4.00 | 32 | 2 | 2.0296 | 0.0636 | 2.0355 |

- **Replicas:** 74 adaptive replicas vs `64 * 5 = 320` uniform replicas to reach the same
  worst-case error across all 5 points (23.1% of uniform, a **76.9% reduction** in replica
  count).
- **Bead-steps (core-hour proxy):** `sum(counts .* M) = 656` vs `64 * sum(M) = 4608`
  (14.2% of uniform, an **85.8% reduction** in bead-steps), because the low-temperature
  points with larger `M` needed only the pilot batch.

## Not adopted

- **Scheduler wrappers or CLI parsing in `src/`.** SGE, Slurm, and PBS conventions vary
  across clusters and require printing, `ENV`/`ARGS` parsing, and shell invocation, which
  conflict with `--trim=safe` and add non-physics complexity to the package.
- **Stopping individual chains on their own error inside a scan.** Creates selection bias
  and requires per-chain autocorrelation floors (ADR 0029); fixed-length independent
  replicas eliminate both issues and parallelise trivially across cluster array tasks.
- **Returning `Union{Int, Nothing}` from `next_allocation`.** Violates the no-`Union`
  coding rule; returning `0` on 1-based vectors models "all points met target" cleanly with
  a concrete `Int`.
- **Wall-time guard inside `measure!` itself.** Keeping `measure!` purely deterministic in
  step count preserves ADR 0029's contract; wall-time exit lives in `run_checkpointed!`,
  where every early exit leaves an atomic checkpoint that resumes bit-identically.
