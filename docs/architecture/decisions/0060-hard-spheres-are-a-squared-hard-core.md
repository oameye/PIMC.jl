# 0060: Three-dimensional hard spheres are the squared pair table of a hard core

Status: accepted; amends the start of ADR 0034

## Context

The dilute Bose gas in three dimensions is modelled by hard spheres whose diameter a is the
s-wave scattering length. `PairPotentialInteraction` (ADR 0057) squares the pair propagator
of any isotropic potential, a hard core included, and its three-dimensional scenario already
sampled two hard spheres against an exact finite-M reference. A separate
`HardSphereInteraction` with the closed-form Cao-Berne action (J. Chem. Phys. 97, 2382
(1992)) was proposed for the same model. Two implementations of one model need two sets of
tests, docs and box bounds, and the approximate one needed a trait of its own
(`is_pair_propagator`) to be read as one relative path.

Free closed paths of a degenerate gas are wider than the spacing and overlap a core of
comparable size with certainty, so dense gases found no start. The box bound L ≥ 8√σ of ADR
0034 was not measured with a core in two and three dimensions.

## Decision

- Hard spheres are `PairPotentialInteraction(HardCorePotential(a); rmax)`. `HardCorePotential`
  is an exported pair potential, V = ∞ below a and 0 beyond, and replaces the test helper of
  the same meaning. Its docstring recommends rmax = a + 7√σ (derivations §20).
- With a core in two and three dimensions every worldline starts straight at a uniform random
  point and is redrawn where it has a link of zero weight; the ordered start of one dimension
  stays (derivations §20).
- The box bound stays L ≥ 8√σ in two and three dimensions for a core of any size. The bias at
  8√σ does not grow with a (derivations §20), since a table of range below L/2 meets one image
  of the core per link. Only on the line, where a core forbids crossing at any length, does the
  free length L - 2a enter (ADR 0058).
- `is_pair_propagator` is removed. No interaction declares it apart from its default, so
  `link_geometry` and the box check read `is_exact_propagator`.

Measured with λ = 1/2 for a/√σ = 0.25, 0.5, 1, 2 and 3, against a table that finer grids and a
wider range change by at most 3.4·10⁻⁶ of the excluded volume of a link (derivations §20):

| quantity | Cao-Berne | table, rmax = a + 7√σ, defaults |
|---|---|---|
| ∫d³r ⟨\|Δe^u\|⟩ over free links, over the excluded volume of a link | 2.6·10⁻² to 1.0·10⁻¹ | 1.7·10⁻⁶ to 7.4·10⁻⁵ |
| the same, signed | 1.9·10⁻⁶ to 2.8·10⁻⁴ | 1.6·10⁻⁶ to 1.3·10⁻⁵ |
| two trapped bosons (β = 1, M = 10), energy error over the interaction energy | 2.1·10⁻⁵ to 3.8·10⁻³ | 1.4·10⁻⁶ to 1.2·10⁻⁵ |
| the same, exchange probability, relative error | 0.24 % to 11 % | below 2·10⁻⁵ |

Cost, for N = 64 bosons at the ideal-gas T_c with `canonical_moves` (na³ = 10⁻⁴, 10⁻³, 10⁻²,
0.1 at a/√σ = 0.5, 1, 2, 3): the table costs 1.5 times Cao-Berne per link near the core and
less on the links of a gas, most of which lie beyond rmax. A chain runs 4.1, 3.5, 2.9 and 1.4
times as many steps per second, since a finite range lets the moves prune pairs. Construction
takes about 3 s per system.

## Not adopted

- **`HardSphereInteraction` with the Cao-Berne action.** It approximates the propagator by the
  image of a plane tangent to the sphere. Its link weights are off by 3 % to 10 % of the
  excluded volume. The errors cancel in that integral but not in observables: the energy of two
  trapped bosons is off by up to 4·10⁻³ of their interaction energy and the exchange
  probability by up to 11 %, growing with a/√σ. Its infinite range evaluates every pair, which
  made it 1.4 to 4.1 times slower per step than the table, and it needed
  `is_pair_propagator`. Being closed form with no setup does not outweigh that.
- **The zero-range (Bethe-Peierls) contact in three dimensions.** Its two-body propagator is
  exact (Yan and Blume, PRA 91, 043607 (2015)), but for three or more bosons the Hamiltonian
  is unbounded below (Thomas collapse, the Efimov effect), so the chain has no continuum
  limit. For a > 0 the propagator also carries the dimer, which a repulsive gas must exclude
  (the problem ADR 0008 met in two dimensions).
- **A hard-sphere type over the table**, building a `PairPotentialInteraction` with a fixed
  rmax. It would rename one call, fix a range the user may trade against accuracy and
  pruning, and add a type to every gate list. The potential carries the physics.
- **The free-length bound L - 2a ≥ 8√σ in two and three dimensions.** Measured not to be
  needed, it would refuse boxes whose bias is below 2·10⁻⁵.

## Consequences

One hard-sphere implementation, exact for two particles at the tabulated τ, with pruning and
Takahashi-Imada, checked by the three-dimensional scenario of ADR 0057 against its
partial-wave transfer matrix. The start changes the draw order of the systems with a core in
two and three dimensions, whose golden records are re-recorded. The workload
`hard_spheres_N8_M12` puts the hard core of the table under the golden, inference,
allocation, trim and benchmark checks. A hard-sphere system pays a setup of seconds, shared
by preparing the interaction once.
