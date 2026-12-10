# 0072: The inverse-square pair propagator has zero pair virial

Status: accepted

## Context

An exact pair propagator contributes a link action u(r, r′; τ) = ln[ρ(r, r′; τ)/ρ₀(r, r′; τ)],
and its contribution to `VirialEnergy` is the link virial of ADR 0073,
-∂_τu - (∂_{ln a}u)/(2τ), with a a uniform scale of both endpoints. The inverse-square
interaction is homogeneous of degree -2, so its physical pair virial vanishes, but the
pair-action identity must show that this remains the correct link virial at finite τ.

## Decision

`InverseSquarePropagator` implements the link hook of ADR 0073: `has_virial` and
`has_pair_action_virial` are true and `pair_action_virial` returns zero. Under a uniform scaling of both relative-link endpoints by a, the angle c is fixed and
z = |r||r′|/(2σ) scales as a². Hence

    ∂_{ln a} u = 2z ∂_z u = -2τ ∂_τ u.

The exact pair-link contribution to the virial estimator is

    -∂_τ u - (∂_{ln a} u)/(2τ) = 0,

which agrees with U + r·∇U/2 = 0 for U = g/r². The external-potential term and the usual
free-link image correction remain unchanged. A two-particle trapped test checks the estimator
against the exact finite-M spectrum.

## Not adopted

- `pair_virial(U, rr) = 0`. The value agrees, but `pair_virial` is the bead quantity
  U + r·∇U/2 of a primitive pair potential, and the interface test checks it against the
  potential read from the link action at r = r′, which an exact propagator does not obey.
  The link hook keeps one meaning per name (ADR 0073), and its interface test checks the zero
  against a finite difference of the action under endpoint scaling.
- Numerical differentiation of the pair action under coordinate scaling. It adds hot-path
  evaluations and a step-size error to an estimator whose physical virial is known exactly.

## Consequences

- `VirialEnergy` is available for the inverse-square propagator in one, two and three
  dimensions under `Primitive` and `TakahashiImada`, when the external potential meets the
  estimator's existing contract.
- This adds an estimator only; it does not change the sampled weight or its time-step error.
