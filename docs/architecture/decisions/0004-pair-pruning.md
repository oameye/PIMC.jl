# 0004: Skip provably non-interacting particle pairs

Status: accepted

## Context

A finite-range pair action (the tabulated contact propagator) is exactly zero for most pairs, yet every move evaluated all N pairs.

## Decision

Each worldline keeps a bound `radius[p]` about its centre bead. By the triangle inequality on the torus, pairs whose bounds are farther apart than the range plus a 1e-9 relative margin are skipped. Interactions with infinite range never prune.

The contract of `interaction_range(U) = R` is that the pair action and its derivative vanish when either end of a link is beyond R. Both ends would not suffice: the link from slice M of p ends on the first bead of the next particle of the permutation, which the bounds of p do not cover, so only the start of that link is known to be out of range. The tabulated contact propagator satisfies it because it takes the pair propagator to be free as soon as either end leaves its table (`rr > rmax²` or `rr′ > rmax²`); a primitive pair potential of finite range does not, and keeps `R = Inf`. The contract excepts a link with its other end inside the hard core, whose action stays `-Inf`. Checking the core first is required: a bead inside the core of another is the end of one link and the start of the next, and both may have their other end beyond R. Pruning loses no overlap, because a skipped link starts beyond R, and an overlap at its far end is the start of the next link of those two particles, which is evaluated whenever a move changed either bead.

## Consequences

Pruning only skips exact zeros, so chains are bit-identical with and without it (`test/moves/pruning.jl`). The bounds are refreshed by the configuration mutators. `test/system/interface.jl` checks the either-end zeros for every interaction with a finite range.
