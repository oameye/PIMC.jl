# 0006: Per-move scratch buffers

Status: rejected (shared workspace retained); revisited with the worm algorithm (ADR 0014), still retained

## Context

All scratch buffers live in one `Workspace` inside `System`, so a new move edits `system.jl` and every system carries buffers for moves it never uses.

## Decision

Proposed: each move owns its buffers, sized when `thermalise!` or `measure!` first sees the system. This changes move construction (moves would need the system or lazy sizing) and so the public API.

## Consequences

Retained: one `Workspace` per `System`. Per-move buffers need the system's sizes, so they
would either bind each move to one system at construction (a breaking API change that also
stops one move tuple from driving several systems) or be sized lazily on first use. Lazy
sizing allocates only once per move and shape, but it puts a reachable `resize!` branch on
the move's path, which the static allocation proof (`@test_noalloc`) rejects, and a move tuple
shared by systems of different shapes would reallocate on every switch. Moves
already carry mutable counters, so moving buffers into them would not make a move tuple
shareable across threads either. The
shared workspace costs a few kilobytes per system and one file edit per new move; the deletion
test favours keeping it. The worm algorithm adds open-worldline state to `System` in any case,
so the question is reopened with that design.

Revisited (ADR 0014): the worm moves reuse the bridge, potential and weight buffers and add
none, so the shared workspace still costs nothing extra.
