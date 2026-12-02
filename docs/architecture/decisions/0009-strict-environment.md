# 0009: One test environment, JET held at 0.12

Status: accepted

## Context

StrictModeTest, which provides the allocation proofs and the golden runs, requires JET 0.12. The other gates would also run on JET 0.13.

## Decision

All gates share the test environment, with JET at 0.12 and StrictMode and StrictModeTest at exact versions. A second environment for the StrictMode gates was tried and removed: it doubled the instantiation, the Makefile targets and the CI matrix for the sake of one minor version of JET.

## Consequences

The `jet` and `inference` gates run on JET 0.12 until StrictModeTest supports a newer one. Dependabot proposes the bump, and the gates show whether it works.
