# 0011: Gate lists derived from directories

Status: accepted

## Context

The list of quality gates was written in the Makefile and again in the CI matrix and drifted.

## Decision

A gate is a file in `test/quality/` or `test/strict/`. The Makefile uses a wildcard and CI builds the matrix in a listing job; `exemptions.jl` is excluded as shared data.

## Consequences

Adding a gate needs no edit outside its own file.
