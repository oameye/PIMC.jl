# 0034: The one-dimensional contact interaction is `LiebLinigerInteraction(g)`, with g = Inf the hard core

Status: accepted; amends the pair-action geometry of ADR 0022

## Context

Issue #47 asks for the 1D contact interaction g δ(x₁ - x₂) (Lieb-Liniger) with the exact
two-body pair action, and for its hard-core (Tonks-Girardeau) limit. The issue proposed that
`ContactInteraction`, today two-dimensional, accept `dim = 1` instead of a new type. The 1D
relative propagator has a closed form (derivations §18), so no table is needed, and the
hard core is its g → ∞ limit.

Three existing pieces did not fit. The pair action received |r|², |r′|² and |r - r′|² of the
minimum images of the pair on each slice. When the relative coordinate passes the antipode
x = ±L/2 between two slices those are not the ends of one link: the 1D side test would read
the link as crossing contact, which a hard core forbids. The initial placement rejected only
beads closer than `hard_core_radius`, which a hard core of point particles that may not
cross does not have, and free paths of a degenerate hard-core gas cross with certainty, so
redrawing them never succeeds. And the hot path may depend on Base only (AGENTS.md), while
erfcx lives in SpecialFunctions.

## Decision

- A new exported type `LiebLinigerInteraction(g)` with 0 < g ≤ Inf, checked by
  `prepare_interaction` to be used with `dim = 1`. It is its own prepared form: g, τ and λ
  are runtime values, and κ = g/(4λ) is formed per call.
- The hard core is `LiebLinigerInteraction(Inf)`, a value of the coupling, not a type. The
  pair action branches on `isinf(g)` at run time: ln(1 - exp(-|x||x′|/σ)) on one side,
  `-Inf` for a crossing link.
- `link_geometry(U, a, a′, b, b′, δ, L)` becomes public and owns the reading of a pair link.
  Where a component of r′ - r exceeds L/2, a pair propagator (`is_exact_propagator`) gets one
  link: the end farther from contact is moved by a box length, so that the link is read
  against the nearest δ image and reads the same backwards. A primitive pair potential keeps
  the minimum image of each slice, where its periodic potential is evaluated. In the common
  case nothing is moved and no rounding is added. Every recorded chain of main is
  bit-identical.
- `hard_core_radius` is deleted. It duplicated the `-Inf` region of `pair_action`, no package
  code read it once the placement evaluates the pair action, and its value 0 for the 1D hard
  core contradicted its name. The `interaction_range` contract is stated through the pair
  action: a link may stay `-Inf` with one end out of range only if its other end lies where
  every link has action `-Inf`.
- The initial placement has one owner, `initialise_paths!`. In one dimension, when the pair
  action of a crossing link is `-Inf`, the worldlines start straight and ordered at spacing
  2 initial_extent/N; otherwise free paths are drawn and a worldline with any pair link of
  zero weight is redrawn.
- √π erfcx(z) below z = 8 is a Chebyshev series of 43 terms, accurate to 9·10⁻¹⁶ relative,
  and above it the asymptotic series serves h, h′ and q; the pair action depends on Base
  alone. SpecialFunctions stays a dependency for the Bessel functions of the 2D table setup.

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
- Only dd as the minimum image of r′ - r, with |r′|² of the wrapped end. The three numbers
  then describe no link: a link past the antipode longer than (√2 - 1)L reads as crossing.
- Always moving the far end r′. The result then depends on the direction of the link, and
  for a link that ends near contact it is read against the δ image farther from it.
- The link frame for a primitive pair potential as well. Its action would no longer be the
  periodic potential of each slice, which changes the sampled weight of `HarmonicInteraction`
  in a small box.
- A rounding `min_image` of r′ - r on every link. Measured in separate processes, base and
  candidate alternating, it cost 5.6 % on the thermodynamic energy of the contact worm
  workload (1706 → 1801 ns); the branch on |r′ - r| > L/2 costs 1 to 2 % there
  (1725 to 1735 ns) and nothing outside the noise on the other contact and harmonic
  workloads.
- Falling back to an ordered start after the random placement fails. Two mechanisms, and
  the random one spends 10⁴ draws per worldline before giving up.
- The libm erfc through `Base.libm_name`, which is not public API, or SpecialFunctions'
  `erfcx`, which calls a library loaded at run time and fails the allocation gate.

## Consequences

- Two bosons are exact at any M against the Bethe ansatz on a ring and against the
  transfer matrix in a trap; two hard-core bosons equal two free fermions at any τ. On a ring
  of two link lengths the sampled hard-core pair matches the transfer matrix of its own
  weight. For N > 2 the hard-core pair product is not exact at finite τ (derivations §18);
  the four-body test compares with the Bose-Fermi mapping and states its measured error.
- In one dimension a hard core allows only the exchanges that move every particle to its
  neighbour round the ring, which local `Permute` proposals rarely reach. The sampled
  distribution is unaffected; the mixing of these sectors is not addressed here.
- Without pruning, a 1D contact system evaluates every pair; a neighbour structure is needed
  before N reaches the hundreds.
- Two workloads, `lieb_liniger_N4_M16` and `tonks_N4_M16`, put the 1D interaction under the
  golden, inference, allocation, trim and benchmark checks.
