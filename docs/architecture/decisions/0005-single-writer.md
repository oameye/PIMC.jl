# 0005: One writer for configuration state

Status: accepted

## Context

Positions, the potential cache, worldline bounds and the permutation were written from three moves and the initialiser, so a new cached quantity had to be added in six places.

## Decision

`initialise_paths!` (at construction), `write_chain!`, `shift_worldline!`, `exchange_tails!` and `refresh_bounds!` in `system.jl` are the only writers; `test/quality/source_rules.jl` rejects, in any other file, an assignment to `r`, `pot`, `radius` or `next` (indexed, broadcast, through `view`/`@view`, or in a tuple swap), a binding that aliases one of them (`r = s.r`, `(; r) = s`), and a `!` call that receives one. A view bound to a local name and written later is beyond a syntax check; `check_invariants` catches it when it leaves a cache stale. Each leaves every cache consistent with the positions. `PIMC.check_invariants` (public, not exported) verifies the invariants.

## Consequences

Swap refreshes some bounds twice, an O(M) cost against its O(MN) acceptance. Bounds are deterministic in the positions, so the redundancy cannot change a chain.
