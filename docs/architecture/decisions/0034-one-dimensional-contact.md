# 0034: The one-dimensional contact interaction is `LiebLinigerInteraction(g)`, with g = Inf the hard core

Status: accepted; amends the pair-action geometry of ADR 0022

## Context

Issue #47 asks for the 1D contact interaction g δ(x₁ - x₂) (Lieb-Liniger) with the exact
two-body pair action, and for its hard-core (Tonks-Girardeau) limit. The issue proposed that
`ContactInteraction`, today two-dimensional, accept `dim = 1` instead of a new type. The 1D
relative propagator has a closed form (derivations §18), so no table is needed, and the
hard core is its g → ∞ limit.

Two existing pieces did not fit. The pair action received dd = |r - r′|² with r and r′ the
minimum images of the pair on each slice, so a relative coordinate that passes the antipode
x = ±L/2 between two slices was read as a link of length about L through contact. A 1D
hard core would forbid that link, and a finite coupling would weight it by about
1 - 2κσ/L instead of 1. The initial placement rejected only beads closer than
`hard_core_radius`, which a hard core of point particles that may not cross does not have.

## Decision

- A new exported type `LiebLinigerInteraction(g)` with 0 < g ≤ Inf, checked by
  `prepare_interaction` to be used with `dim = 1`. It is its own prepared form: g, τ and λ
  are runtime values, and κ = g/(4λ) is formed per call.
- The hard core is `LiebLinigerInteraction(Inf)`, a value of the coupling, not a type. The
  pair action branches on `isinf(g)` at run time: ln(1 - exp(-|x||x′|/σ)) on one side,
  `-Inf` for a crossing link.
- `link_geometry` returns dd as the squared minimum image of r - r′: the relative link is the
  nearest image of r′ - r. The value differs from before only for a link whose relative
  coordinate crosses the box boundary; every recorded chain is bit-identical.
- The initial placement redraws a worldline when any of its pair links has pair action
  `-Inf`, whatever the cause, instead of testing bead distances against
  `hard_core_radius`. `hard_core_radius` stays public with its contract stated as the radius
  of the region that the `interaction_range` contract exempts; it is 0 for the 1D hard core.
- The interaction declares `is_exact_propagator`, has no finite range (a crossing link has a
  correction at any length) and no pair virial.
- erfcx is formed as exp(z²) erfc(z) with the libm erfc and an exact split of z², below
  z = 8, and from its asymptotic series above. The erfcx of SpecialFunctions calls a library
  loaded at run time, which the allocation gate rejects in the sampling loop.

Considered and not adopted:

- `ContactInteraction` accepting `dim = 1`, as the issue proposed. Its coupling g0 is
  dimensionless with scattering length exp(-2π/g0), its keywords `rmax`, `ngrid` and `rtol`
  describe a table the 1D form does not have, and the type `prepare_interaction` returns would
  depend on the runtime value of `dim`, so `System` would not infer and the trim check would
  fail. Concepts with different meanings and parameters are not merged for uniformity
  (AGENTS.md). ADR 0016 keeps the dimension out of type names; the Lieb-Liniger name comes
  from the physics, as `ContactInteraction` is checked to be two-dimensional.
- `ContactInteraction1D`: a dimension in a type name, which ADR 0016 rules out.
- A separate `TonksInteraction` or `HardCoreInteraction` type. The hard core is the limit of
  the same propagator and the same geometry; g is problem data (AGENTS.md), and a second type
  would duplicate the 1D geometry and its tests.
- A negative g selecting the hard core, as the worm-pimc reference code does. It overloads a
  physical parameter (an attractive coupling) with a flag.
- Passing the box side to the pair action so that it can detect a wrapped relative link.
  The nearest-image relative link in `link_geometry` serves every interaction, and it fixes
  the same misreading for the 2D table, where it was negligible only through rmax < L/2.
- Deleting `hard_core_radius`. No package code reads it after this change, but it states the
  exemption in the `interaction_range` contract that the generic interface test checks, and
  its callers are tests of the 2D contact interaction outside the scope of #47. Whether to
  delete it is left as a judgment for a later change.
- Keeping SpecialFunctions' `erfcx`. Its library call allocates on first use, so the
  allocation gate fails for the pair action.

## Consequences

- Two bosons are exact at any M against the Bethe ansatz on a ring and against the
  transfer matrix in a trap; two hard-core bosons equal two free fermions at any τ. For
  N > 2 the hard-core pair product is not exact at finite τ (derivations §18); the four-body
  test compares with the Bose-Fermi mapping and states its measured pair-product error.
- In one dimension a hard core allows only the exchanges that move every particle to its
  neighbour round the ring, which local `Permute` proposals rarely reach. The sampled
  distribution is unaffected; the mixing of these sectors is not addressed here.
- Without pruning, a 1D contact system evaluates every pair; a neighbour structure is needed
  before N reaches the hundreds.
- Two workloads, `lieb_liniger_N4_M16` and `tonks_N4_M16`, put the 1D interaction under the
  golden, inference, allocation, trim and benchmark checks.
