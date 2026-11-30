# 0007: Carlo.jl as a package extension, not the core loop

Status: accepted (issue #9)

## Context

Carlo.jl offers MPI scheduling, checkpointing and output. It brings 84 dependencies and 0.47 s load time against 0.06 s for PIMC, and its dynamic scheduler cannot be trimmed.

## Decision

The core keeps its own allocation-free, trimmable loop. Carlo integration is a weak-dependency extension.

## Consequences

Gates 4 to 6 keep applying to the core.
