# 0001: Problem data are runtime values; model choices are types

Status: accepted

## Context

Particle number, bead count, β, box size and step sizes vary between runs. Making them type parameters would compile a new method instance per run, slow first use and blow up the trimmed binary.

## Decision

`System{P,I}` is parameterised only on its potential and interaction types. Everything else is a concrete runtime field. User models extend `AbstractPotential` or `AbstractInteraction`, the one extension boundary.

## Consequences

One compiled sweep per model combination. Spatial dimension stays runtime until a measurement shows specialisation pays.
