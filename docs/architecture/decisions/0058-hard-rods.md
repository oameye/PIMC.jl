# 0058: One-dimensional hard rods are `HardRodInteraction(a)`, and the hard point is a = 0

Status: accepted; amends ADR 0034

## Context

Hard rods of length a in one dimension (Tonks 1936) cannot come closer than a. Their pair
propagator follows from that of hard points by the method of images about the face of the
core: for a link from x to x′ on one side, ρ/ρ₀ = 1 - exp(-(|x| - a)(|x′| - a)/σ), and zero
for a link that enters the core or crosses it (derivations §18). At a = 0 this is the hard
core that ADR 0034 implemented as `LiebLinigerInteraction(Inf)`, a value of the coupling with
a run-time branch in its pair action and derivative. A rod length is a new parameter that the
contact coupling does not have, so the hard-core family needs a home of its own, and the hard
point must not be implemented twice.

The relative coordinate of two rods on a ring moves between the two faces of the core, a ring
of length L - 2a. The reading of a pair link (§1) leaves out the far face, whose image term
weighs up to exp(-(L - 2a)²/(4σ)) per link. The box bound L ≥ 8√σ of ADR 0034 does not see a.

## Decision

- A new exported type `HardRodInteraction(a)` with 0 ≤ a < Inf, checked by
  `prepare_interaction` to be used with `dim = 1`, an exact propagator (and so a pair
  propagator) with no range and no virial. a is problem data, a positional physical
  parameter like g.
- The hard point is `HardRodInteraction(0)`. `LiebLinigerInteraction(g)` takes 0 < g < Inf and
  its error for g = Inf names the rods; its pair action loses the `isinf` branch. Every caller
  of `LiebLinigerInteraction(Inf)` (the `tonks_N4_M16` workload, the scenario and system tests)
  moves to `HardRodInteraction(0)`. At a = 0 the exponent is formed as √(|x|²|x′|²)/σ, the
  form of the hard point, so the recorded `tonks_N4_M16` chain is bit-identical.
- An internal `pair_free_length(U, L)`, L by default and L - 2a for rods, and `System`
  requires `pair_free_length(U, L) ≥ 8√σ` in addition to L ≥ 8√σ. At a = 0 it is the existing
  bound; for rods the far face then weighs below e⁻¹⁶ per link. `PAIR_PROPAGATOR_BOX` is
  unchanged.
- That N rods fit is checked by the existing ordered start: the worldlines start straight at
  spacing 2 initial_extent/N, and a spacing of at most a (N a ≥ L with the default extent of
  the whole box) gives a link of zero weight and an `ArgumentError` at construction.
- The reference on a ring is the Tonks mapping with its twist: in yᵢ = xᵢ - (i - 1)a the rods
  are hard points on L - N a, but the ring boundary shifts every y by a, so
  kⱼ(L - N a) = 2π Iⱼ - K a with K = 2π ΣIⱼ/L. Hard points on L - N a without the twist are
  not the rods' energy (3.8274 against 3.9080 for four rods of length 1 on 10 at β = 1).

Considered and not adopted:

- A keyword `LiebLinigerInteraction(g; a = 0)`. Finite g with a > 0 is a δ shell at the face
  of a core, not a model in the literature, and the rod length would be a field that the
  finite-coupling formulas ignore unless they grow a second geometry. Concepts with different
  parameters are not merged for uniformity.
- `HardRodInteraction(a)` for a > 0 only, keeping `LiebLinigerInteraction(Inf)` as the hard
  point. Two types would hold one formula, the hard core would be spelled two ways, and the
  limit a → 0 would leave the type at an arbitrary point. ADR 0034 rejected a separate
  hard-core type because it would duplicate the geometry of the contact interaction with no
  new parameter; the rod length is that parameter.
- A finite g kept continuous up to Inf in one type. A scan of g that reaches the hard core now
  changes type at its end; the hard core is a separate model with its own parameter, and the
  continuity is tested (`LiebLinigerInteraction(1e9)` against `HardRodInteraction(0)`).
- A generic free length from the -Inf region of the pair action, found by bisection at
  construction, for every interaction. It would also tighten the bound of the two-dimensional
  `ContactInteraction`, whose core is below about 0.4√σ by its validity guard and whose measurement
  at 8√σ (ADR 0034) includes it, and change accepted boxes there. A trait on the type keeps the
  change local to the rods.
- The bound exp(-(L - 2a)²/(4σ)) ≤ e⁻⁸, L - 2a ≥ 4√2 √σ. It matches the per-link criterion of
  ADR 0034 more tightly, but a second constant with its own measurement buys a factor √2 of
  free length; 8√σ is one rule that reduces to the existing one at a = 0.
- An explicit N a < L check in `System`. The ordered start already refuses every start of zero
  weight, including a compressed `initial_extent`, through the one placement path.
- Forming (|x| - a)(|x′| - a) also at a = 0. It rounds differently from √(|x|²|x′|²) and would
  require re-recording the hard-point chain for no change of the physics.

## Consequences

- Two rods are exact at every M against the twisted Bethe ansatz, which a centre-of-mass and
  relative form confirms independently. Four rods carry the pair-product error of the hard
  core; measured against the continuum it is resolved at τ = 0.25 and not at τ ≤ 0.1.
- The `hard_rods_N4_M16` workload puts rods of finite length under the golden, inference,
  allocation, trim and benchmark checks.
- Branches from before this change that construct `LiebLinigerInteraction(Inf)` must move to
  `HardRodInteraction(0)` when they merge.
