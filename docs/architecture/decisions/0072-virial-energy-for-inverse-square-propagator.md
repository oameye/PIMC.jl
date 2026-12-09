# 0072: The inverse-square pair propagator has zero pair virial

Status: accepted

## Context

`VirialEnergy` requires each interaction to provide the bead-local quantity
U(r) + r·∇U(r)/2. Exact pair propagators instead contribute a link action
u(r, r′; τ) = ln[ρ(r, r′; τ)/ρ₀(r, r′; τ)]. A generic virial implementation for them would
need the scaling derivative of that link action. The inverse-square interaction is
homogeneous of degree -2, so its physical pair virial vanishes, but the pair-action identity
must show that this remains the correct estimator contribution at finite τ.

## Decision

For `InverseSquarePropagator`, declare `has_virial = true` and return zero from `pair_virial`.
Under a uniform scaling of both relative-link endpoints by a, the angle c is fixed and
z = |r||r′|/(2σ) scales as a². Hence

    ∂_{ln a} u = 2z ∂_z u = -2τ ∂_τ u.

The exact pair-link contribution to the virial estimator is

    -∂_τ u - (∂_{ln a} u)/(2τ) = 0,

which agrees with U + r·∇U/2 = 0 for U = g/r². The external-potential term and the usual
free-link image correction remain unchanged. A two-particle trapped test checks the estimator
against the exact finite-M spectrum.

## Not adopted

- A generic exact-propagator virial interface. The scale derivative depends on the propagator
  and is not determined by the existing time derivative alone. Other exact propagators remain
  unavailable to `VirialEnergy` until their own pair-link derivations are made.
- Numerical differentiation of the pair action under coordinate scaling. It adds hot-path
  evaluations and a step-size error to an estimator whose physical virial is known exactly.

## Consequences

- `VirialEnergy` is available for the inverse-square propagator in one, two and three
  dimensions under `Primitive` and `TakahashiImada`, when the external potential meets the
  estimator's existing contract.
- This adds an estimator only; it does not change the sampled weight or its time-step error.
