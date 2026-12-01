# 0012: The include order is the dependency order

Status: accepted

## Context

One Julia module resolves names at run time, so nothing stops a file from calling a function
defined in a file included after it. The sweep driver in `moves.jl` called `measure!` from
`measurements.jl`, which made moves and measurements mutually aware and the documented
dependency graph false.

## Decision

`src/PIMC.jl` includes files in dependency order and each file uses only names it defines
or that earlier files define. The driver lives in `run.jl`, included last, as the one place
that combines moves and measurements. `test/quality/layering.jl` enforces the rule from the
syntax of `src/`.

## Consequences

A new move touches `moves.jl` and a new measurement `measurements.jl`; neither touches the
other. The check maps each name to the first file defining it, so a method added in an
earlier file for a function owned by a later file is reported and must move.
