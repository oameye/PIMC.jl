# 0006: Per-move scratch buffers

Status: rejected (shared workspace retained); revisit when the worm algorithm adds moves

## Context

All scratch buffers live in one `Workspace` inside `System`, so a new move edits `system.jl` and every system carries buffers for moves it never uses.

## Decision

Proposed: each move owns its buffers, sized when `thermalise!` or `run!` first sees the system. This changes move construction (moves would need the system or lazy sizing) and so the public API.

## Consequences

Retained: one `Workspace` per `System`. Per-move buffers need the system's sizes, so they
would either bind each move to one system at construction (a breaking API change that also
stops one move tuple from driving several systems) or be allocated or resized inside
`thermalise!`/`run!`, which breaks the zero-allocation contract for repeated short runs. Moves
already carry mutable counters, so moving buffers into them would not make a move tuple
shareable across threads either. The
shared workspace costs a few kilobytes per system and one file edit per new move; the deletion
test favours keeping it. The worm algorithm adds open-worldline state to `System` in any case,
so the question is reopened with that design.
