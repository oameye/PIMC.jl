# 0009: StrictMode gates in a separate environment

Status: accepted

## Context

StrictModeTest pins JET 0.12 while the test environment uses JET 0.13.

## Decision

`test/strict/` is its own environment outside the workspace and holds the gates that need it (`allocations`, `golden`).

## Consequences

Two environments to instantiate; the Makefile and CI list the gates from the directories.
