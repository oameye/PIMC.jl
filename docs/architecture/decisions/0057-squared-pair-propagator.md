# 0057: Pair potentials get their pair action by matrix squaring, tabulated when a System is built

Status: accepted

## Context

The package had pair actions only for interactions with a closed form: the contact
propagators (`ContactInteraction`, `LiebLinigerInteraction`) and the harmonic pair in the
primitive approximation. A realistic short-range potential such as the helium potential of
Aziz needs the pair-product action of its own two-body propagator, which has no closed form;
the primitive action of such a potential needs a time step far below the one the pair
product allows (Ceperley, Rev. Mod. Phys. 67, 279 (1995)). The propagator of a central
potential is computed by matrix squaring (Storer, J. Math. Phys. 9, 964 (1968); Klemm and
Storer, Aust. J. Phys. 26, 43 (1973)). One canonical route is wanted for any isotropic V(r),
with or without a hard core, in one to three dimensions, whose hot path is a table lookup
that is allocation-free and resolved at compile time.

## Decision

- **The potential is a type.** A user subtypes `AbstractPairPotential` and implements
  `pair_potential(V, r)` and optionally `core_radius(V)`, both `public`. `AzizPotential`
  (HFDHE2) is exported as the reference case. `PairPotentialInteraction(V; rmax, ngrid,
  nangle, nsquare)` holds the potential and the tuning numbers as keywords; the potential is
  never called during sampling.
- **The table is built at `prepare_interaction`**, for the dimension, τ and λ of the
  `System`, into a `PairPotentialPropagator` (public) of two `Array{Float64, 3}`: v = u - ln W
  and ∂v/∂τ on (sin(θ/2), r, r′), W the image factor of a hard core. It is an exact
  propagator (`is_exact_propagator`), so `TakahashiImada` and the box rule L ≥ 8√σ apply as
  for the contact propagators. A prepared propagator can be shared between systems with the
  same dimension, τ and λ.
- **Squaring.** Partial waves in two and three dimensions; the line, or the half-line beyond
  a core, in one. Each propagator starts from the primitive approximation at τ/2^K with the
  free radial propagator exact and, for a core, the flat-wall image factor, and is squared K
  times (default 10, at most 20, error 4⁻ᴷ) on banded grids nested from the table grid, by
  the trapezoidal rule with an end correction where the integrand is odd. The τ-derivative
  is squared alongside, so ∂u/∂τ comes from the same sums and not from a difference of
  tables.
- **V is cut off at rmax in the squaring.** The start uses V(r) for a < r < rmax, V(rmax)/2 on
  the grid point at rmax (the mean of the two sides of the jump, which keeps the trapezoidal
  sums second order there) and 0 beyond, so the table is the pair action of V cut off at
  rmax and a tail correction is defined against it. The lookup returns 0 for a link with an
  end beyond rmax, which keeps the range contract of ADR 0004 (`interaction_range` = rmax)
  whatever the table holds; that differs from the pair action of the cut V by at most about
  τ|V(rmax)| next to rmax.
- **A potential may diverge at the origin without a declared core.** V is read above the
  core radius only, except at contact on the line. At the origin in two and three
  dimensions it is not needed, since the free radial propagator vanishes there. On the line
  contact is a grid point, where V(0) is read and may be `Inf` (zero start weight); NaN or
  -Inf there throws an `ArgumentError` naming `core_radius`. Contact on the line is read directly rather than extrapolated, so
  its same-side and crossing entries are one.
- **The floor of the table.** Entries with ρ/(ρ₀W) < e⁻²⁵ hold u = -25 and ∂u/∂τ = 0. The
  first radius, extrapolated from the next four, is the floor where one of them is.
- **Grid and interpolation.** A uniform radial grid from the core radius to rmax, uniform in
  η = sin(θ/2), with tricubic Lagrange interpolation. The grid does not depend on τ.
  Beyond rmax a link is free. Accuracy at the defaults: helium at τ = 0.025 K⁻¹ to
  6·10⁻⁴ in u at worst and 9·10⁻⁵ rms up to t = 10, and to 0.16 next to the angle cutoff
  (1.4·10⁻⁵ of the free weight there); the harmonic pair to 10⁻⁶. The defaults favour
  accuracy over construction time (about 1 s), which is paid once per system.
- **Construction stays on Base.** The free radial propagator takes e⁻ᶻ I_ν and its slope
  from `scaled_besseli_slope` (ADR 0064).
  The squaring is a hand-written banded product rather than a dense BLAS product.
- **Existing interactions keep their own actions.** `ContactInteraction`,
  `LiebLinigerInteraction` and `HarmonicInteraction` are not migrated.

## Not adopted

- **A `Function` field for V.** Forbidden by the coding rules (non-concrete field, opaque to
  trimming) and no better than a one-method subtype.
- **Migrating the existing interactions.** The contact interactions are zero-range limits
  defined by a scattering length or a δ strength, not a potential the squaring can sample
  on a grid; their closed forms are exact. `HarmonicInteraction` is the primitive action of
  a smooth pair potential, a different approximation with a virial estimator; its exact
  pair action is available through `PairPotentialInteraction` if wanted.
- **Even and odd channels in one dimension.** A crossing link is their difference, which
  cancels to e⁻ᵗ of the terms; squaring on the line keeps it to rounding.
- **Ceperley's fit of u to a polynomial in (q, s², z²) per radius (u_kj).** Exact only to the
  fit order at large angles and not a gain over direct interpolation when the table is
  built per system; the direct table keeps the error controlled by grid parameters alone.
- **A uniform grid in cos θ.** The free weight at large separation is concentrated near
  θ = 0 as e^{-r r′ θ²/(4σ)}; a grid in sin(θ/2) with the cutoff t = r r′ η²/σ ≤ 20 places
  the nodes where the weight is.
- **Dense matrix products through LinearAlgebra/BLAS.** The banded sums are cheaper than a
  dense product at these sizes, keep the derivative in the same loop, and leave the package
  without a BLAS dependency for trimming.
- **Squaring the full V out to the edge of the domain** (rmax + 7√σ), with the lookup cut at
  rmax. The table is then the pair action of neither V nor the cut V: inside rmax its paths
  see part of the tail, which a tail correction would count twice (helium at rmax = 3.5 Å,
  τ = 0.025 K⁻¹: u = 0.159 at r = r′ = 3.45 Å against 0.109 for the cut V, ∂u/∂τ 5.42 K
  against 3.51 K). Only its τ → 0 limit is the cut V.
- **V(rmax) whole on the grid point at the cut.** The trapezoidal sums then integrate the
  jump to first order in the step: 9·10⁻⁴ in u next to rmax for the helium table, against
  4·10⁻⁶ with the mean.
- **Refusing a potential that diverges at the origin, or requiring a core for it.** In two
  and three dimensions the start vanishes at the origin whatever V is, so a declared core
  would only add the wall-factor error of a curved core. On the line a value at contact is
  needed, and `Inf` is the exact statement of a divergence there.
- **A line grid shifted by half a step, which avoids contact.** The table radii would then
  miss contact, and links at contact would be extrapolated as in two and three dimensions.
- **Gregory end weights.** They lowered the accuracy on the integrands that are even about
  the lower end, where the plain trapezoidal rule is spectral.
- **Tail corrections beyond rmax.** Not applied; rmax is a user choice to be set where V is
  negligible.

## Consequences

Any isotropic pair potential, including a hard core, gets an exact-propagator pair action
with a one-method subtype. Construction costs 0.3 to 1.1 s per system for the cases measured and the lookup about
60 ns per link. The squaring and its numerics are derived in `docs/derivations.md` §20 and
tested against exact propagators, a trap spectrum and the exact finite-M transfer matrices
of sampled pairs in one and three dimensions.
