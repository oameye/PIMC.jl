# 0002: Moves and measurements are tuples

Status: accepted

## Context

A `Vector{MonteCarloMove}` dispatches dynamically on every step and blocks `--trim=safe`.

## Decision

`thermalise!` and `run!` take tuples. `select_and_step!` and `measure_all!` recurse over the tuple, so every call is resolved at compile time.

## Consequences

Adding a move is a new type with `attempt!`, `tune!` and a `stats::MoveStats` field. The set of moves in one run is fixed at the call site.
