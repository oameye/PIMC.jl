# 0073: Exact pair propagators provide a link virial

Status: accepted

## Context

`VirialEnergy` previously used `pair_virial(U, rr)` for every pair interaction. That quantity
is the slice-local `U + r·∇U/2` of a primitive pair potential. An exact pair propagator
contributes to the sampled action through both endpoints of a link, so its virial depends on
`rr`, `rr′`, `dd` and `τ`. The type of the interaction alone does not say whether it has a
virial: a prepared specification may become an exact propagator, and an exact propagator such
as the inverse-square interaction may intentionally have no virial estimator.

## Decision

Keep `pair_virial(U, rr)` for primitive pair potentials. Add a distinct optional
`pair_action_virial(U, rr, rr′, dd, τ, λ)` hook and the `has_pair_action_virial(U)` trait for
exact pair propagators. The default trait is false. An interaction enables `VirialEnergy`
through `has_virial(U)` only when it implements the applicable hook. `VirialEnergy` calls the
link hook when its trait is true and otherwise retains the primitive pair hook.

The exact link contribution is

    -∂τ u - (r·∇ᵣ + r′·∇ᵣ′)u/(2τ),

where `u` is the logarithm of the relative propagator divided by the free relative
propagator. Lieb-Liniger and finite-length hard-rod propagators implement this derivative
analytically. Exactness alone does not opt an interaction into this hook; the inverse-square
propagator's slice-local hook remains separate.

## Considered and not adopted

- **Overload `pair_virial` with link arguments.** This would give one name two physical
  meanings and make primitive and exact interactions share a misleading contract.
- **Infer support from `is_exact_propagator`.** Exactness does not imply a supplied estimator,
  and this would enable the inverse-square case without a derived contribution.
- **Use a finite difference in `VirialEnergy`.** It would add multiple propagator evaluations
  to each measurement and introduce a step-size error. Each exact interaction can derive its
  scaling derivative from its own action.

## Consequences

- Exact pair interactions can add a link virial without changing the primitive pair API.
- An exact propagator opts in explicitly, independently of its preparation specification or
  exactness trait.
- The interface test checks the link virial against a finite difference of endpoint scaling.
  Finite-M trapped-pair scenarios check Lieb-Liniger and hard rods against an independent
  transfer-matrix energy and include a Displace-dominated hard-rod chain.
