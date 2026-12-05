# 0027: The open worldline is read through `worm_head`, `worm_tail` and `worm_gap`

Status: accepted; `is_applicable` is a query, not a hook for a new move, since ADR 0061

## Context

G-sector estimators need the state of the worm. Examples are the Matsubara Green's function
from the gap, the one-body density matrix from the head-tail displacement (#18), and the
exact head-to-tail test of docs/derivations.md §12.6. Before this record, the public API
exposed only `sector(s)`. The head particle, its slice and the gap were fields of the
internal `Worm`, and tests may not read fields.

A reader has to give the two ends of the open worldline and the number of links missing
between them. It must not open a way to write the worm. The worm is consistent with the
caches of the system only through its moves (0005, 0013).

## Options

1. **One snapshot struct**, `worm(s)`, returning an immutable value with head, tail and gap.
   This adds a public type whose only job is to carry three values. It hides nothing, so by
   the deletion test it spreads no complexity it removes. In `Sector.Z` it needs either a
   sentinel value or a second type.
2. **Positions of the ends** as vectors. This copies or views data that `positions(s)`
   already owns, so positions would have two sources. It also hides which particle carries
   each end, and an estimator needs that for the permutation cycle.
3. **Head and gap only.** This is the smallest set. The tail would then be derived by the
   caller: it lies `gap` links after the head, on the head's particle or, past slice M, on
   the particle that follows it in the permutation. That puts the chain order across slice
   M into every estimator, and it needs a permutation reader that this stack does not have.
4. **Three readers.** `worm_head(s)` and `worm_tail(s)` return `(particle, slice)`, and
   `worm_gap(s)` returns an `Int`.
5. **Sentinels in Z.** Return `(0, 0)` or `nothing` when no worm is open. This encodes
   absence as data, and AGENTS.md rules that out (no `nothing`, no Union).

## Decision

Option 4.

- `worm_head(s)` and `worm_tail(s)` return `@NamedTuple{particle::Int, slice::Int}`. The
  position of either end is `positions(s)[:, slice, particle]`, so `positions` stays the
  single source of positions.
- Both throw an `ArgumentError` in `Sector.Z`. A caller checks `sector(s)` first, as it
  already must, because measurements are taken in Z only.
- `worm_gap(s)` is 1..m̄ in `Sector.G`, with m̄ the largest gap of the `OpenClose` that
  opened the worm, and 0 in `Sector.Z`. The 0 in Z is the definition of the sector, not a
  sentinel.
- All three are exported. A user who measures in the G sector types them, as they type
  `positions` and `sector`.
- The tail is computed from the head and the gap inside the package, where the chain order
  is known.

## Consequences

- G-sector tests and estimators read the worm through the public API.
  `test/moves/worm_head_tail.jl` reads it between short `measure!` calls, and
  `test/moves/worm.jl` checks the contract in both sectors and the inference of the three
  readers.
- The `Worm` struct can change its storage, for example to store the tail, without changing
  the readers.
- The readers return values, not views, so they cannot write the worm.
- `measure!` still observes the Z sector only. An estimator that accumulates in G needs its
  own observation path, which #18 owns.
- `to_sector!(s, moves, target)` (exported) runs the chain into a sector, and `is_applicable(move, sector)` (public) declares where a move acts. Both had been helpers of the workloads that restated what the driver knows; reading the head and the tail needs the first, and a move type added by a user needs the second.
