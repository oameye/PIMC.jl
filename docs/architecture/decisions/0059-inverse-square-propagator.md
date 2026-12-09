# 0059: The inverse-square interaction sums its partial waves directly, with Bessel functions from Base

Status: accepted

## Context

The pair-propagator machinery (`is_pair_propagator`, the joint relative link, the box bound
of ADR 0034) had exact cases in one dimension only (`LiebLinigerInteraction`) and a tabulated
approximation in two (`ContactPropagator`). The repulsive inverse-square potential g/r² has
an exact relative propagator in every dimension: wave ℓ is the free radial propagator with its
Bessel order ℓ + (d - 2)/2 raised to νℓ = √((ℓ + (d - 2)/2)² + γ), γ = g/(2λ)
(derivations §19). Its main role is an exact test case for pair propagators in two and three
dimensions: the pair action, the relative link of a trapped pair and the acceptance of the
moves (its limit, the periodic box, is under Consequences). Accuracy and a clear error
statement matter more than speed. Three choices had real alternatives: how to sum the partial
waves, where the Bessel functions come from, and what the one-dimensional case is.

## Decision

- **Direct partial-wave sum.** In two and three dimensions the pair action is the logarithm of
  A e^{z(1 - c)} Σ_ℓ wℓ Qℓ(c) Ĩ_{νℓ}(z), Qℓ the Chebyshev or Legendre polynomial, summed term by
  term until the bounds wℓ Ĩ_{νℓ} fall to 10⁻¹⁷ of their sum past ℓ + μ = √z (about 9√z
  terms) or underflow to zero, which ends the sum for every z, also where the bounds are
  subnormal. In one dimension the even and odd waves share the order ν = √(1/4 + γ) and the sum
  closes: ρ/ρ₀ = √(2πz) e⁻ᶻ I_ν(z) on one side of contact.
- **Bessel functions from Base.** `scaled_besseli(ν, z)` = e⁻ᶻ I_ν(z) uses Debye's uniform
  expansion for ν ≥ 15, Hankel's expansion for z > 40, two terms of the power series for
  z < 10⁻⁴, where Miller's recurrence overflows near z = 10⁻⁶⁰, and Miller's backward
  recurrence normalised by the Gegenbauer expansion of eᶻ between. Measured against the power
  series in 512-bit arithmetic for ν ≤ 1000 and z from the smallest subnormal number to 1000,
  it is within 5·10⁻¹⁵ of 1/√(2πz), the error that enters the propagator; the relative error
  is within 10⁻¹⁴ below ν = 15 and grows to 2.5·10⁻¹³ near underflow above it. It is `public`,
  so that the test checks it directly.
- **Error statement.** For backward links the sum cancels, and ρ/ρ₀ carries an absolute error
  of about 10⁻¹⁵ e^{z(1 - c)}; since z(1 - c) ≤ |r - r′|²/(4σ), the propagator is off by at most
  about 10⁻¹⁵ of the free peak on any link. The ratio is kept in [0, 1], where the repulsion
  holds it; a link whose ratio rounds to zero or below gets zero weight. The τ-derivative is
  that of the action as evaluated, 0 where the ratio is held at 1. The evaluation is one
  deterministic function, so detailed balance holds exactly for the evaluated weight.
- **Two types.** The user writes `InverseSquareInteraction(g)`; `prepare_interaction` returns
  `InverseSquarePropagator(g, dim)`, since the pair action receives squared lengths only and
  the sum depends on the dimension. g, τ and λ stay runtime values, and the dimension is a
  runtime field with one branch per call, as for `ContactInteraction` and its prepared table.
- **One dimension is impenetrable.** For any g > 0 both waves vanish at contact, so a crossing
  link has zero weight. The existing machinery applies unchanged: `forbids_crossing` sees the
  `-Inf` of a crossing link and the worldlines start ordered (ADR 0034). At γ → 0 the pair
  action tends to the hard point `HardRodInteraction(0)`, not to the free one.
- **The box.** The pair link is read against the nearest image of contact; the 1/r² tails of
  the other images are not summed, so the sampled interaction is that of the minimum-image
  separation, stated in the docstring. `PAIR_PROPAGATOR_BOX` is unchanged.

Considered and not adopted:

- **A closed form in two and three dimensions.** None exists: the orders νℓ are not equally
  spaced, so neither a recurrence in ℓ nor a generating function sums the waves; the
  semiclassical exp(-τg/(|r||r′|)) is the large-z limit only.
- **Tabulation at preparation** (per-wave tables of I_{νℓ}/I_{ℓ+μ} in z, or a table in
  (r, r′, c) as for the 2D contact). It adds an interpolation error that must be bounded
  separately, and the number of waves grows with the largest z a box admits, which the table
  would have to bound with a cutoff. Direct evaluation has one error statement and no grid.
- **SpecialFunctions' `besseli`.** It calls a library loaded at run time (AMOS through
  OpenSpecFun), which ADR 0034 found to fail the allocation gate for `erfcx`, and the hot path
  depends on Base alone.
- **Miller's recurrence for every argument.** Its cost grows as z per order and as z^{3/2} per
  link, where the asymptotic regions cost a constant per order.
- **Precomputing the orders νℓ in the prepared type.** They depend on λ, which the pair
  action receives per call, and a square root per wave is negligible against the Bessel
  function.
- **Clamping only by the Feynman-Kac bound without a zero-weight branch,** i.e. log of a
  negative ratio. It would return NaN into the acceptance.
- **Accepting g = 0 or an attractive g in one dimension** (-1/4 < γ < 0 is admissible). g = 0
  is a discontinuous limit (the even wave changes order from -1/2 to 1/2), and the attractive
  side needs a choice of self-adjoint extension; neither is needed for the test role.
- **A generic virial for exact pair propagators.** Each propagator needs a derivation of the
  scale derivative of its pair action. The inverse-square case is now derived and enabled in
  ADR 0072; the other exact pair propagators still have no pair virial.

## Consequences

- The partial waves ℓ ≤ 2 of the package's pair action, projected out by quadrature, reproduce
  the exact eigenvalues t^{2n + νℓ + 1} of the trapped relative chain to 10⁻¹⁰ in one, two and
  three dimensions, and to 10⁻¹⁴ on finer grids. Two trapped particles match the exact
  finite-M energy and exchange in every dimension; the 2D virial estimator also matches the
  exact finite-M energy (ADR 0072). Three Calogero particles match the continuum.
- A pair link costs about 0.1 μs in one dimension and 1 to 12 μs in two and three (z from
  0.5 to 250), against 0.1 μs for the contact table. Pairs are not pruned: the interaction
  has no finite range.
- Every exact test is in a harmonic trap at L = 12, where the relative coordinate stays far
  from the antipode. The reading of a pair link past the antipode in two and three dimensions
  (`link_geometry`) has no exact finite-M test with this interaction: the kernel of a
  reference must integrate the joint reading over the link of the second particle, O(n^{3d})
  evaluations on a grid of n points per axis, and was not built. That reading is checked by
  the geometric tests of `link_geometry` in every dimension, and against exact finite-M
  results on the one-dimensional rings of §18 only.
- Two workloads, `calogero_N4_M16` (worm moves, one dimension) and `inverse_square_N3_M8`
  (canonical moves, three dimensions), put the interaction under the golden, inference,
  allocation, trim and benchmark checks.
