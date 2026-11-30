# 0004: Skip provably non-interacting particle pairs

Status: accepted

## Context

A finite-range pair action (the tabulated contact propagator) is exactly zero for most pairs, yet every move evaluated all N pairs.

## Decision

Each worldline keeps a bound `radius[p]` about its centre bead. By the triangle inequality on the torus, pairs whose bounds are farther apart than the range plus a 1e-9 relative margin are skipped. Interactions with infinite range never prune.

## Consequences

Pruning only skips exact zeros, so chains are bit-identical with and without it (`test/moves/pruning.jl`). The bounds are refreshed by the configuration mutators.
