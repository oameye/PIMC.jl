# 0008: Validity limit of the 2D contact propagator

Status: accepted

## Context

The upper-branch pair-product propagator is not positive for large scattering length; at g0 = 8 even the exact two-boson Tr(P e^{-βH}) is negative.

## Decision

The docstring states the limit a/ℓ ≪ 1 and the tests validate distinguishable g0 = 2, 4 and bosonic g0 = 1, 2 against the exact trapped pair.

## Consequences

Strong coupling needs a different propagator, not a code fix.
