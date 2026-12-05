# 0034: The one-dimensional contact interaction is `LiebLinigerInteraction(g)`, with g = Inf the hard core

Status: accepted; amends the pair-action geometry of ADR 0022; the hard core moved to `HardRodInteraction(0)` by ADR 0058; the trait `is_pair_propagator` removed by ADR 0060

## Context

Issue #47 asks for the 1D contact interaction g δ(x₁ - x₂) (Lieb-Liniger) with the exact
two-body pair action, and for its hard-core (Tonks-Girardeau) limit. The issue proposed that
`ContactInteraction`, today two-dimensional, accept `dim = 1` instead of a new type. The 1D
relative propagator has a closed form (derivations §18), so no table is needed, and the
hard core is its g → ∞ limit.

Three existing pieces did not fit. The pair action received |r|², |r′|² and |r - r′|² of the
minimum images of the pair on each slice. When the relative coordinate passes the antipode
x = ±L/2 between two slices those are not the ends of one link: the 1D side test would read
the link as crossing contact, which a hard core forbids. Which link the pair took is decided
by the two particles' own links, which the per-slice separations do not show: two particles
that move apart past the antipode never meet. The initial placement rejected only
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
  For a pair propagator the relative link is the dominant term of the two-particle weight:
  displacement D = Δa - Δb, the difference of the two particles' minimum-image links, from
  the end nearer to contact at its minimum image (derivations §1). In one dimension this is
  the image of contact nearest the link, the reading is continuous, and it is unchanged by
  exchanging the particles or reversing the link. Where D equals r′ - r of the per-slice
  minimum images nothing changes and no rounding is added, so the reading changes no
  recorded chain. The left-out images weigh below exp(-L²/(8σ)) per link. `System` requires
  L ≥ 8√σ, σ = 2λτ, of every pair propagator and throws an `ArgumentError` below it: there
  the left-out weight is below e⁻⁸ = 3.4·10⁻⁴ per link and the energy of two hard-core
  bosons on a ring 1.4·10⁻⁴ low, against 0.019 at 6√σ and 0.49 at 4√σ (derivations §18).
  The bound is measured in one and two dimensions. In two dimensions, for two bosons of
  `ContactInteraction(3)` (a/√σ = 0.25, M = 4, σ = 0.25, rmax = 1.9√σ), the sampled energy
  lies above that of the weight with every image of the two links by

  | L/√σ | sampled - reference | relative |
  |------|---------------------|----------|
  | 4    | 0.0717 ± 0.0002     | 0.47     |
  | 5    | 0.01314 ± 0.00008   | 0.025    |
  | 6    | (1.94 ± 0.03)·10⁻³  | 1.7·10⁻³ |
  | 8    | (7.5 ± 1.7)·10⁻⁶    | 4·10⁻⁶   |
  | 10   | (1.3 ± 0.8)·10⁻⁹    | 7·10⁻¹⁰  |

  from 10⁷ independent samples of free paths reweighted to both weights; a range up to the
  antipode gives (2.2 ± 1.0)·10⁻⁵ at 8√σ. From 6√σ on this shift is 6 to 20 times smaller
  than that of the one-dimensional hard core, an absolute comparison of two different
  systems: competing images of a relative link change its pair factor only where one passes
  within reach of contact, a factor of order (√σ/L)^(d-1), while the weight of the images,
  exp(-L²/(8σ)), is the same in every dimension (derivations §18).
- A new trait `is_pair_propagator(U)` says that the pair action is a function of one path
  of the relative coordinate, and selects that reading. An exact two-body propagator is one,
  so the trait defaults to `is_exact_propagator(U)`, the single declaration of
  `ContactInteraction`, `ContactPropagator` and `LiebLinigerInteraction`; an approximate
  pair-product action, a path function too, declares it alone. `System` throws an
  `ArgumentError` for an interacting `U` declared exact and not a pair propagator, which
  would be read per slice and weigh pairs past the antipode wrongly. A primitive pair potential
  keeps the minimum image of each slice, where its periodic potential is evaluated.
- `hard_core_radius` is deleted. It duplicated the `-Inf` region of `pair_action`, no package
  code read it once the placement evaluates the pair action, and its value 0 for the 1D hard
  core contradicted its name. The `interaction_range` contract is stated through the pair
  action: a link may stay `-Inf` with one end out of range only if its other end lies where
  every link has action `-Inf`.
- The initial placement has one owner, `place_paths!`. In one dimension, when the pair
  action of a crossing link is `-Inf`, each worldline starts straight and ordered at spacing
  2 initial_extent/N; otherwise it is a free path drawn at random. Either way it is checked
  against the worldlines placed before it for links of zero weight: a drawn one is redrawn,
  and an ordered one that fails, such as rods longer than the spacing, throws an
  `ArgumentError`.
- √π erfcx(z) below z = 8 is a Chebyshev series of 43 terms, accurate to 1.1·10⁻¹⁵ relative,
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
- The per-slice separations with the end farther from contact moved by a box length where
  |r′ - r| > L/2. It describes one link, but not always the one the particles took: for
  |D| > L/2 it keeps a subdominant term. On a ring of L = 8√σ it reads the energy of two
  hard-core bosons 0.029 low, against 1.4·10⁻⁴ for the joint reading.
- Contact at the image nearest the midpoint of the link, in every dimension. It equals the
  chosen rule in one dimension; in d ≥ 2 it can read a bead inside a finite core against a
  farther image when |D| is close to L, and the overlap would go unseen.
- The probability-weighted sum over the relative images, exact for two particles up to the
  images of contact (derivations §1). It needs a pair action for every image with weight and
  a derivative of the logarithm of a sum on the links the images reach; at L ≥ 8√σ, as
  required anyway, it changes the weight by less than 3.4·10⁻⁴ per link, and by less than
  2·10⁻⁸ at L ≥ 12√σ.
- Selecting the reading by `is_exact_propagator` alone. That trait admits `TakahashiImada`;
  a user pair-product action that is not exact would get the per-slice reading.
- A separate `is_pair_propagator` with default `false`. A user interaction declaring only
  `is_exact_propagator` would silently get the per-slice reading, 0.029 low in the energy
  of two hard-core bosons at L = 8√σ.
- A bound of 12√σ, the value first stated in the docstrings. It refuses the measured case
  L = 8√σ, whose bias is below the statistical error of a long run.
- A bound per dimension or per interaction, a trait such as a smallest box of each pair
  propagator. The two-dimensional data reach the accuracy of one dimension at 8√σ near
  7√σ, a gain of one √σ in the box side, and below 6√σ the two-dimensional bias is no
  longer small. A second value with its own measurement and tests is not worth that √σ.
  The hard-core test of `test/moves/moves.jl` runs at L = 3.6 = 8.05√σ.
- Always moving the far end r′. The result then depends on the direction of the link, and
  for a link that ends near contact it is read against the δ image farther from it.
- The link frame for a primitive pair potential as well. Its action would no longer be the
  periodic potential of each slice, which changes the sampled weight of `HarmonicInteraction`
  in a small box.
- A rounding `min_image` of r′ - r on every link. Measured in separate processes, base and
  candidate alternating, it cost 5.6 % on the thermodynamic energy of the contact worm
  workload (1706 → 1801 ns).
- Forming D on every link, in the same loop as the minimum images or in a second one called
  with the caller's views. Both cost 12 to 27 % on the thermodynamic energy (an inlined loop,
  and a call through which the views are passed and rooted). The chosen form reads a link
  of a finite-range propagator jointly only when both ends are in range and the two
  particles can have moved L - 2R apart; it costs nothing measurable on the energy of the
  contact workloads and 3 to 5 % on their moves, where most evaluated pairs are in range.
  For the one-dimensional contact gas every link is read jointly: 4 % on the energy at
  finite g, 19 % on the hard-core energy, 1 to 3 % on the moves.
- Falling back to an ordered start after the random placement fails. Two mechanisms, and
  the random one spends 10⁴ draws per worldline before giving up.
- The libm erfc through `Base.libm_name`, which is not public API, or SpecialFunctions'
  `erfcx`, which calls a library loaded at run time and fails the allocation gate.

## Consequences

- Two bosons are exact at any M against the Bethe ansatz on a ring and against the
  transfer matrix in a trap; two hard-core bosons equal two free fermions at any τ, and on
  a ring of L = 8√σ, where the pair passes the antipode in one link in five, they match the
  exact energy to 1.4·10⁻⁴. Smaller boxes, where the left-out images matter (20 % at
  L = 4√σ), are refused.
  For N > 2 the hard-core pair product is not exact at finite τ (derivations §18);
  the four-body test compares with the Bose-Fermi mapping and states its measured error.
- In one dimension a hard core allows only the exchanges that move every particle to its
  neighbour round the ring, which local `Permute` proposals rarely reach. The sampled
  distribution is unaffected; the mixing of these sectors is not addressed here.
- Without pruning, a 1D contact system evaluates every pair; a neighbour structure is needed
  before N reaches the hundreds.
- Two workloads, `lieb_liniger_N4_M16` and `tonks_N4_M16`, put the 1D interaction under the
  golden, inference, allocation, trim and benchmark checks.
- The start that redraws whole free paths changes the draw order of the one workload that
  rejects draws at the start, so `hardcore_N16_M20` is re-recorded; every other recorded
  chain is bit-identical.
