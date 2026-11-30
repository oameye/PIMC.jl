# 0005: One writer for configuration state

Status: accepted

## Context

Positions, the potential cache, worldline bounds and the permutation were written from three moves and the initialiser, so a new cached quantity had to be added in six places.

## Decision

`write_chain!`, `shift_worldline!` and `exchange_tails!` in `system.jl` are the only writers. Each leaves every cache consistent with the positions. `PIMC.check_invariants` (public, not exported) verifies the invariants.

## Consequences

Swap refreshes some bounds twice, an O(M) cost against its O(MN) acceptance. Bounds are deterministic in the positions, so the redundancy cannot change a chain.
