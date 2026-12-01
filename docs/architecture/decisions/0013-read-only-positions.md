# 0013: `positions(s)` is a read-only view

Status: accepted

## Context

`positions(s)` returned the live position array. Writing through it changed beads without
updating the potential cache, the worldline bounds or anything a future cache adds, and the
corruption surfaced only as wrong physics.

## Options

1. Live array with a documented no-write rule. Free and unchanged, but the invariant is held by
   every caller's discipline: the module leaks its caching.
2. A copy per call. Safe, but allocates `dim × M × N` floats on every call, and the snapshot
   no longer follows the system.
3. A read-only `AbstractArray` wrapper. Zero copy, follows the system, supports every read
   (`size`, indexing, broadcasting, `copy`, `==`, `vec`); writing raises
   `CanonicalIndexError`. The return type changes from `Array` to an `AbstractArray`.

## Decision

Option 3: `positions(s)` returns `PIMC.Positions`, which wraps the array and defines only
reads. `parent(positions(s))` returns the array itself, documented as bypassing the caches;
the invariant tests use it to seed corruption.

## Consequences

Code that needs a plain `Array` calls `copy(positions(s))`. The caching invariant is now
enforced by `System` instead of documented for its callers.
