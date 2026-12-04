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
  times (default 10, error 4⁻ᴷ) on banded grids nested from the table grid, by the
  trapezoidal rule with an end correction where the integrand is odd. The τ-derivative is
  squared alongside, so ∂u/∂τ comes from the same sums and not from a difference of tables.
- **Grid and interpolation.** A uniform radial grid from the core radius to rmax, uniform in
  η = sin(θ/2), with tricubic Lagrange interpolation. The grid does not depend on τ.
  Beyond rmax a link is free (V cut at rmax). Accuracy at the defaults: helium at τ = 0.025
  K⁻¹ to 10⁻³ in u at worst, 5·10⁻⁵ rms; the harmonic pair to 10⁻⁶. The defaults favour
  accuracy over construction time (about 1 s), which is paid once per system.
- **Construction stays on Base and SpecialFunctions** (`besselix`, already a dependency).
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
- **Gregory end weights.** They lowered the accuracy on the integrands that are even about
  the lower end, where the plain trapezoidal rule is spectral.
- **Tail corrections beyond rmax.** Not applied; rmax is a user choice to be set where V is
  negligible.

## Consequences

Any isotropic pair potential, including a hard core, gets an exact-propagator pair action
with a one-method subtype. Construction costs 0.3 to 1.1 s per system for the cases measured and the lookup about
60 ns per link. The squaring and its numerics are derived in `docs/derivations.md` §19 and
tested against exact propagators, a trap spectrum and the exact finite-M transfer matrices
of sampled pairs in one and three dimensions.
