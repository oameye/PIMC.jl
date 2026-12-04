# 0007: Carlo.jl as a package extension, not the core loop

Status: accepted, not yet implemented (issue #144, item 6)

## Context

Carlo.jl offers MPI scheduling, checkpointing and output. It brings 84 dependencies and 0.47 s load time against 0.06 s for PIMC, and its dynamic scheduler cannot be trimmed.

## Decision

The core keeps its own allocation-free, trimmable loop. Carlo integration, when it is built, will be a weak-dependency extension.

## Consequences

The allocation and trim gates keep applying to the core.
