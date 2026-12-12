# 0091: Versioned binary state files and offline pooling

Status: accepted

## Context

Cluster runs are bounded by wall-clock limits and often split across independent job-array
tasks (#144, items 3 and 4). Two capabilities are needed:

1. Checkpointing a running simulation so that an interrupted run can resume bit-identically,
   including open worms, grand-canonical runs, and partially thermalised moves.
2. Saving observables from independent runs and pooling them offline into a single combined
   result with blocked errors and between-replica errors (`replica_error`), matching
   in-memory `pool!` bit for bit.

Both must preserve PIMC.jl's core constraints: zero new dependencies, concrete types, no
`Union` types, no runtime dispatch, and full compatibility with `juliac --trim=safe`.

## Decision

**Versioned, length-prefixed binary format in pure Base IO.** `src/state_io.jl` defines a
compact little-endian binary format using only `Base.write` and `Base.read` on `IO`:

- Header (16 bytes): 8-byte magic `PIMCSTAT`, `UInt32` version (`1`), and `UInt32` section
  bitmask (`SECTION_SYSTEM = 1`, `SECTION_MOVES = 2`, `SECTION_OBSERVABLES = 4`).
- Each present section is framed by its `UInt32` tag and `UInt64` payload byte length,
  written via an `IOBuffer` so that the format works on both seekable and non-seekable `IO`
  streams.

Length-prefixed sections allow one format to serve full checkpoints (`save_state(path, s,
moves, obs)`), partial checkpoints (`save_state(path, s)` or `save_state(path, s, moves)`),
and lightweight observables-only outputs (`save_state(path, obs)`). `read_observables!` and
`pool_state!` skip any leading system and moves sections in fixed-size chunks without
constructing a `System` or moves.

**Minimal public API.** Six functions are exported:

- `write_state(io, ...)` and `read_state!(io, ...)`: stream-level write and restore.
- `save_state(path, ...)` and `load_state!(path, ...)`: file-level atomic write and restore.
- `read_observables!(io, observables)`: restore only the observables section from a stream.
- `pool_state!(observables, path_or_io)`: pool the observables section of a saved state
  directly into `observables` via `pool!`.

All observable-taking entry points accept both `Tuple` and `NamedTuple` via separate
methods, avoiding `Union` types.

**System state and cache recomputation.** The system section records validation metadata
(`dim`, `M`, `capacity`, ensemble flag, `β`, `L`, `λ`), active particle count `N`, the
original `seed` (as provenance), the five `UInt64` words of `Xoshiro`, the four `Worm`
fields, `next[1:N]`, and `r[:, :, 1:N]`. On `read_state!`, metadata and bounds (particle
count, worm invariants, permutation bijection, and box coordinates in `[-L/2, L/2)`) are
validated before committing, and `s.rng` is restored directly so the caller does not need to
re-supply the original seed when constructing the target `System`. Unused particle slots
`(N+1):capacity` are zeroed, and all derived caches (`pot`, `radius`, `pairs`,
`force_cache`) are recomputed so `check_invariants(s)` passes cleanly.

Because `pot`, `radius`, and `pairs` are pure functions of `r`, `next`, and `worm`,
recomputing them reproduces the uninterrupted chain bit for bit across canonical, worm
(closed and open), grand-canonical, pair-propagator, and non-coupled `TakahashiImada`
workloads. For coupled-force `TakahashiImada` (where incremental `move_bead!` updates
accumulate rounding of order machine epsilon in `force_cache`), recomputing `force_cache`
from `r` removes that drift while preserving positions and estimates to machine precision.

**Moves and observables via static traversal.** Each move writes a `UInt8` type tag, its
`MoveStats`, and its parameters and tuning state (`Displace.step`, `Reshape.slices`, and
`OpenClose`'s `sector_weight`, `level`, `window_open`, `tuned`, and `visits` histogram),
traversed by static tuple recursion. Observables use the same `@generated` fieldwise
traversal as `pool!`: only `BinningAccumulator` (including `parts`, `part_deviations`, and
`part_squares` for `replica_error`), `RatioAccumulator`, and `HistogramAccumulator` are
serialized; scratch arrays, `OpenClose` references, and immutable setup parameters are
skipped. `pool_state!` reads each accumulator into a temporary accumulator and calls
`pool!`, producing results bit-identical to in-memory `pool!`.

**Atomic file writes.** `save_state` writes to a temporary file created in
`dirname(abspath(path))` via `mktemp`, flushes and closes it, and renames it into place with
`mv(tmp, path; force = true)`, removing the temporary file if an error occurs. Because both
paths live in the same directory, the rename is atomic on POSIX filesystems, so a job killed
mid-write never corrupts an existing checkpoint.

**Errors at the boundary.** Invalid magic bytes, unsupported versions, unknown section
flags, missing sections, truncated streams (`EOFError`), dimension/parameter mismatches,
corrupt counts, and mismatched move or observable types all throw `ArgumentError`.

## Not adopted

- **`Serialization.serialize`.** Not stable across Julia versions, incompatible with
  `juliac --trim=safe`, and would serialize immutable setup products and derived caches.
- **`HDF5.jl` or `JLD2.jl`.** Adds heavy external dependencies and native library
  footprint, and breaks `--trim=safe`.
- **Reconstructing `System` from the file alone.** Potentials, interactions, actions, and
  user-defined extensions are Julia types rather than a closed schema. Having the caller
  construct the typed `System` and restoring dynamic state into it keeps the binary format
  small, type-stable, and extensible without a type-serialization registry.
- **Saving derived caches.** Storing `pot`, `pairs`, `radius`, or `force_cache` would
  enlarge checkpoints and allow inconsistent state on load; recomputing them is fast and
  guarantees `check_invariants(s)`.
