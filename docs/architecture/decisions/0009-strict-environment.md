# 0009: One test environment, JET held at 0.12

Status: accepted

## Context

StrictModeTest, which provides the allocation proofs and the golden runs, requires JET 0.12. The other gates would also run on JET 0.13.

## Decision

All gates share the test environment, with JET at 0.12 and StrictMode and StrictModeTest at exact versions. A second environment for the StrictMode gates was tried and removed: it doubled the instantiation, the Makefile targets and the CI matrix for the sake of one minor version of JET.

## Consequences

The `jet` and `inference` gates run on JET 0.12 until StrictModeTest supports a newer one. Dependabot proposes the bump, and the gates show whether it works.

## The suite has its own environment

The gates share one environment, `test/quality`, as decided above. The test suite does not share it: `test` holds only what the test files load (ParallelTestRunner, SpecialFunctions, LinearAlgebra, Random, Test). With the gate packages in the suite's environment, a test job whose compile cache was stale compiled 65 packages for about 230 s before the first test, under the flags of the test run (bounds checks), which no other job shares. Both environments are members of the workspace, so there is still one resolution and one manifest.

