# 0002: Moves and observables are tuples

Status: accepted

## Context

A `Vector{AbstractMove}` dispatches dynamically on every step and blocks `--trim=safe`.

## Decision

`thermalise!` and `measure!` take tuples. `select_and_step!` and `observe_all!` recurse over the tuple, so every call is resolved at compile time.

## Consequences

Adding a move is a new type in `moves.jl` with `attempt!`, `tune!`, `move_size`, a `weight` and a `stats::MoveStats` field, plus any scratch buffers it needs in the `Workspace` of `system.jl` (ADR 0006). The set of moves in one run is fixed at the call site.
