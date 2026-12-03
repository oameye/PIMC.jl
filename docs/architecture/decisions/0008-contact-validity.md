# 0008: Validity limit of the 2D contact propagator

Status: accepted; the guard on negative weights and the table form are in 0026

## Context

The upper-branch pair-product propagator is not positive for large scattering length; at g0 = 8 even the exact two-boson Tr(P e^{-βH}) is negative.

## Decision

The docstring states the limit a/ℓ ≪ 1. The scenario tests validate distinguishable g0 = 2 and bosonic g0 = 1 against the exact trapped pair; distinguishable g0 = 4 and bosonic g0 = 2 were checked the same way by hand.

## Consequences

Strong coupling needs a different propagator, not a code fix.
