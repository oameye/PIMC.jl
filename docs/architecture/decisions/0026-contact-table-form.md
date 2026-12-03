# 0026: Form of the contact propagator table, and its guard

Status: accepted

## Context

`ContactPropagator` tabulated the scattering correction T(r, r′; σ) and formed the pair
action as ln(1 + 4πσ T exp(dd/(4σ))). T is a quadrature result with an absolute error of
about 10⁻⁴ rtol/(4πσ), and the factor exp(dd/(4σ)) multiplies that error. For
`ContactInteraction(1.0; rmax = 3.0, ngrid = 32)` at σ = 0.1 and radii 2.632 and 2.594 the
pair action was 4·10⁻¹³ at dd = 1, 6.5 at dd = 15 and 27.9 at dd = 23.5, where a repulsive
interaction has ln ρ_pair ≤ 0. Worm moves reach such links: closing a worm of one link
proposes the link from head to tail whatever their distance. On the trapped contact gas
(N = 8, β = 2, M = 20, worm gap 5, 3·10⁵ steps) 102 of 160 chains visited a link with a pair
action above 0.01, up to 27, and one chain in the runs of PR #80 stayed on such a link with
energy 53.5 against 12.2. The canonical moves propose bridges, whose relative links have dd
of order 4σ, where the amplification is harmless.

Issue #15 also asked for a guard against negative propagator weights, 1 + T/ρ₀ < 0. The
upper-branch propagator is negative for some links in every table: at the hard-core radius
for any coupling, and over a wider region as a/√σ grows. A guard on any negative entry
would reject every table, including g0 = 2 at σ = 0.05, which reproduces the exact trapped
pair.

## Decision

- The table holds R = T/ρ₀ at the longest relative link the radii allow, |r - r′| = r + r′,
  and the pair action is ln(1 + R exp(-((r + r′)² - dd)/(4σ))). The exponential is at most 1,
  so no link length amplifies the table error, and R is a slowly varying function, so bilinear
  interpolation is more accurate than for T (derivations §10).
- Grid pairs with (r + r′)² > 2σ ln(10⁴/rtol) are free (R = 0), since the quadrature cannot
  resolve T there. The propagator error is of order √(10⁻⁴ rtol)/(4πσ), 10⁻⁶ of the free peak
  at the default rtol, for every link. The same deterministic function serves every move in
  both directions, so detailed balance is exact for the tabulated weight.
- `prepare_interaction` computes the fraction κ of the scattering correction that lies where
  ρ₀ + T < 0, which the sampler gives zero weight, and throws an `ArgumentError` for
  κ > 0.05. κ is integrated on a radial grid of its own, r = a + 7√σ u² with 48 midpoints in
  u, so it depends on a/√σ alone and not on `rmax` or `ngrid`: 0.003 at 0.19, 0.05 at 0.37,
  0.30 at 0.93.
- κ is a heuristic, not a bound on the bias. The zero weight leaves a bias below the limit,
  which the documentation states with its measured size: against the exact trapped pair at
  σ = 0.05 the two lowest s-wave levels shift by +0.05 % at g0 = 2 (κ = 0.003) and by -0.2 %
  at a/√σ = 0.36 (κ = 0.047), and at that limit the pair propagator for a pair meeting near
  contact is off by a factor 2 (semigroup test, derivations §10). The limit 0.05 is kept: the
  level shift does not grow with κ below it (it vanishes at κ = 0.022, where the hard core and
  the zero weight cancel), so the evidence does not single out a tighter value, and contact
  observables are documented as unreliable near the limit.
- `System` throws an `ArgumentError` when a finite `interaction_range` is not below L/2, so
  the minimum image of a pair inside the range is unique. Interactions of infinite range,
  such as `HarmonicInteraction`, are not limited.

Considered and not adopted:

- Capping the ratio at zero, ln ρ_pair ≤ 0, on the old form. It removes the positive values
  but not the negative ones: noise of the other sign drives the ratio below -1 and forbids a
  link whose true factor is close to 1. It also leaves the amplified error in place below the
  cap, and the interpolation of T, which varies as exp(-(r + r′)²/(4σ)), keeps its error.
- Returning the free value beyond a cutoff in dd. The error at a given dd depends on the
  radii, not on dd alone: a link through the origin has a scattering correction of order one
  at any length, and a link far from it has none. A cutoff in dd is either too strict for
  short links or too loose for long ones; the bound dd ≤ (r + r′)² is exact.
- Computing T/ρ₀ to full relative accuracy at large radii (a time-domain representation
  through the origin, or a steepest-descent contour). It would remove the cutoff, but the
  terms it recovers are below 10⁻⁶ of the free peak, and it needs a second representation of
  the upper-branch propagator with its own validation. The effort does not buy a measurable
  change.
- An `ArgumentError` for any negative weight, as first proposed in #15. It rejects every
  table, as stated above.
- A warning instead of an error. Package code does not log (it breaks trimming), and a
  warning that every strong-coupling run prints is ignored.
- A keyword for the limit. A run outside the range is not made valid by raising the limit;
  strong coupling needs a different propagator (ADR 0008).
- κ summed over the table's own grid. Its value then depended on the grid by up to a factor
  4 (0.005 to 0.019 at g0 = 2, σ = 0.05, between ngrid = 100 and 20), so the same physics
  could be accepted or rejected according to `ngrid`.
- A tighter limit, such as 0.02. The level shifts measured at κ = 0.022 and 0.046 do not
  support it. The large error near the limit is local to pairs that meet near contact; it is
  documented, and a run that measures such quantities can keep κ low by its choice of τ.
- Requiring L/2 - rmax to exceed several √σ in `System`. A wrapped link needs a displacement
  of at least L - 2rmax and gets a correction only within s_max, so the error is negligible
  for any ordinary choice; how much margin is enough depends on the observable, so it stays
  documented guidance.

## Consequences

- The pair action of ordinary links changes by the better interpolation: on the workload
  grid (g0 = 1, rmax = 3, ngrid = 32, σ = 0.1) by 0.003 on average and 0.06 at the 99th
  percentile, near the hard core. The recorded chains of the contact workloads were
  re-recorded.
- κ grows as τ shrinks at fixed a, so refining the time step can move a run outside the range.
  The thesis ring-lattice parameters (g = 2, τ = 0.025, λ = 1/π²) sit at a/√σ = 0.61,
  κ = 0.16, and are rejected; the example now uses g = 1, at a/√σ = 0.026.
- Setup computes fewer table quadratures (the dropped grid pairs) and 1176 more for κ, about
  0.1 s, before the table; a rejected coupling fails before the table is built.
- Tests that built a contact table with rmax ≥ L/2 now use a smaller rmax.
