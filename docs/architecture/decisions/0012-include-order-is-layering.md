# 0012: The include order is the dependency order

Status: accepted

## Context

One Julia module resolves names at run time, so nothing stops a file from calling a function
defined in a file included after it. The sweep driver in `moves.jl` called `observe!` from
`observables.jl`, which made moves and measurements mutually aware and the documented
dependency graph false.

## Decision

`src/PIMC.jl` includes files in dependency order and each file uses only names it defines
or that earlier files define. The driver lives in `run.jl`, included last, as the one place
that combines moves and measurements, which may not use each other's names in either
direction. It is a review rule; no gate checks it.

## Consequences

A new move touches `moves.jl` (and the `Workspace` in `system.jl` if it needs scratch
buffers, ADR 0006) and a new measurement `observables.jl`; neither touches the other. A name belongs to the file declaring it with `function f end`, otherwise to the first
file defining it. Review rejects a method of a declared function placed in an earlier file,
since such a stub would smuggle a later dependency in, and counts qualified uses (`PIMC.f`),
macros and definitions inside top-level conditionals as uses. Local variables, arguments and
field names are not uses, so shadowing a later name locally is allowed.
