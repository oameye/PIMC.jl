# 0014: Canonical worm algorithm in the existing configuration

Status: accepted

## Context

The worm algorithm extends the configuration space by one open worldline (the G sector) so
that permutations are sampled by local moves. It needs worm state (head, tail, which beads
are absent), moves that act only on open or only on closed configurations, and a rule for
when measurements count. The thesis also describes a grand-canonical variant (Insert/Remove,
chemical potential), in which N changes.

## Options

1. A separate `WormSystem` type wrapping `System`. Keeps `System` unchanged, but doubles the
   API (`measure!`, measurements, accessors) and every hot-path function would need methods for
   both.
2. Worm state in `System`, absent beads kept in storage. `r` stays `dim × M × N`; the G
   sector is a small mutable `Worm(head, slice, gap)` with `gap == 0` for the Z sector (a
   count, not `nothing`). The canonical ensemble follows from the storage itself.
3. Grand-canonical storage with a particle capacity and a variable N. Needed for
   Insert/Remove, but every array, the permutation, the workspace and every estimator would
   gain a capacity distinct from N.

## Decision

Option 2, canonical only. Complementary updates are single moves (`OpenClose`,
`AdvanceRecede`) so their selection probability cancels; `Swap` is its own inverse. The
driver skips moves that do not act in the current sector (`applicable`), which is the
identity kernel, and takes measurements in the Z sector only. The G-sector constant
C = w (4πλm̄τ)^(-d/2)/(N M m̄) lives in `OpenClose` as the dimensionless sector weight w,
tuned during thermalisation like the other move sizes. It is the only sector-changing move,
and `measure!` and `thermalise!` reject a tuple with two of them, which would define two targets.
Pair sums skip absent links (`link_present`). The gap stays below M, so absent links lie on
distinct slices and the presence test is O(1).

The shared `Workspace` is kept (ADR 0006): the worm moves reuse its bridge, potential and
weight buffers and add none.

## Consequences

The worm adds three exported moves, `Sector`/`sector` and `sector_weight`. Existing moves,
measurements and golden chains are unchanged. Not covered: the grand-canonical ensemble
(issue #17), G-sector estimators such as the Green's function and one-body density matrix
(issue #18), and moves that act on the present part of an open worldline; the tail moves
only through the Z sector, so G-sector mixing is slow when the head rarely moves
(docs/derivations.md §12.4, issue #16). Each is a separate change on top of this state.
