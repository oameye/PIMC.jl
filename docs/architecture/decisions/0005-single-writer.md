# 0005: One writer for configuration state

Status: accepted

## Context

Positions, the potential cache, worldline bounds and the permutation were written from three moves and the initialiser, so a new cached quantity had to be added in six places.

## Decision

`initialise_paths!` (at construction), `write_chain!`, `shift_worldline!`, `exchange_tails!` and `refresh_bounds!` in `system.jl` are the only writers. The rule is held by review; `check_invariants` catches a foreign write when it leaves a cache stale. Each leaves every cache consistent with the positions. `PIMC.check_invariants` (public, not exported) verifies the invariants.

## Consequences

Permute refreshes some bounds twice, an O(M) cost against its O(MN) acceptance. Bounds are deterministic in the positions, so the redundancy cannot change a chain.
