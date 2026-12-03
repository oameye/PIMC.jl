# 0013: `positions(s)` and `permutation(s)` are read-only views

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

Code that needs a plain `Array` calls `copy(positions(s))`. Accidental writes through the
public accessor are impossible; a deliberate write needs `parent`, whose docstring says it
bypasses the caches, so the invariant no longer depends on every caller remembering a rule.
Reads cost the same as on the array (measured on 3200 elements). The wrapper does not report
the array's `dataids`: `Base.dataids` and `Base.unaliascopy` are not public, and the only
broadcast they would protect writes through `parent`, which already bypasses the caches. The
`parent` docstring warns against mixing the two in one broadcast.

## The permutation

The permutation that closes the worldlines (bead M of particle p links to bead 1 of particle
`next[p]`) had no public accessor, so code on the public API could not follow a worldline
across the closing link: a link estimator under exchange, a cycle-resolved quantity. Two
shapes were considered:

1. A function of one particle, `successor(s, p)`. Reads one entry at a time; walking a cycle
   needs one call per step, finding a predecessor needs N calls, and the name would share a
   verb with the internal bead-level `successor(s, p, j)`, which returns a bead.
2. A read-only `AbstractVector{Int}` wrapper returned by `permutation(s)`, built as
   `Positions` is. Zero copy, follows the system, supports every read (`copy`, `sort`,
   `==`, cycle walks); writing raises `CanonicalIndexError`.

Option 2 is adopted for the same reasons as option 3 above, and for uniformity: the two parts
of a configuration are read the same way. Unlike `Positions`, the wrapper has no `parent`:
no test needs to corrupt the permutation, and `check_invariants` already checks it.
