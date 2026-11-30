# 0003: Per-bead external potential cache

Status: accepted

## Context

Every move needs V at the old beads. Recomputing it doubled the cost of the centre-of-mass move on lattice potentials.

## Decision

`System.pot[j, p]` holds V at every bead. Proposals compute V only at new positions, and the mutators in `system.jl` store it on acceptance.

## Consequences

The cache must equal the recomputed value bit for bit; `check_invariants` tests this after every workload.
