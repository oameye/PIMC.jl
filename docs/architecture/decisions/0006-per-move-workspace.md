# 0006: Per-move scratch buffers

Status: pending: needs a maintainer decision

## Context

All scratch buffers live in one `Workspace` inside `System`, so a new move edits `system.jl` and every system carries buffers for moves it never uses.

## Decision

Proposed: each move owns its buffers, sized when `thermalise!` or `run!` first sees the system. This changes move construction (moves would need the system or lazy sizing) and so the public API.

## Consequences

Not implemented. Recorded as T15.
