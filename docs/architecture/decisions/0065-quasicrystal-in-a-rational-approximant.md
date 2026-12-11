# 0065: Incoherent standing waves are `StandingWaves`, and the quasicrystal runs as a rational approximant

Status: accepted

## Context

Flagship 4 of #146 (item Q10) is the eightfold quasicrystal of Gautier, Yao and
Sanchez-Palencia, PRL 126, 110401 (2021): V = V₀ Σₖ cos²(Gₖ·r) over four mutually incoherent
standing waves at 0°, 45°, 90° and 135° with |Gₖ| = π/a. `OpticalLattice` is the coherent
pattern |Σⱼ exp(i kⱼ·x)|²/n², whose interference terms between the waves this potential lacks,
so the package needs a new potential type.

The waves at 45° and 135° have components π/(a√2) along the axes, irrational relative to π/a,
so the potential has no period along either axis and fits no periodic box. ADR 0023 makes
`System` refuse such a box rather than cut the potential with a seam. The paper uses periodic
boundaries at L = 10, 14 and 20a and does not say how the box meets the potential. Two
options remain:

- **A seam.** Evaluate the exact potential at the wrapped coordinate of the box
  [-L/2, L/2)ᵈ, so that it jumps where the box closes.
- **A rational approximant.** Replace the component 1/√2 of the diagonal waves by p/q. The
  potential then repeats every q·a (or a divisor of it) and fits a box of side q·a.

Both put the same phase mismatch into the box. Along an axis the diagonal waves accumulate
the phase πL/(a√2) across the box, which differs from a whole multiple of π by
ε = π|p - q/√2| for the nearest p, and the approximant p/q is the change of the diagonal
wave vectors that removes it. ε is 0.22 at 10a (7/10), 0.32 at 14a (5/7), 0.45 at 20a
(7/10, period 10a), 0.065 at 17a (12/17) and 0.027 at 41a (29/41). The seam concentrates ε in
a jump at the boundary; the approximant spreads it over the box as a uniform strain of the
diagonal waves, of relative size δ = |p√2/q - 1|: 1.0 % at 10a, 14a and 20a, 0.17 % at 17a
and 0.03 % at 41a.

## Decision

- **The type.** `StandingWaves(waves)`, from a vector of pairs `Vₖ => Gₖ` of an amplitude and
  a wave vector, in any dimension the wave vectors share, with value, virial, gradient and
  Hessian, so that both actions and both energy estimators accept it. A pair keeps each
  amplitude with its wave vector, which two aligned collections would not. The
  two-dimensional convenience `StandingWaves(depth, angles; spacing = 1.0)` builds one wave
  of amplitude `depth` per angle, with |G| = π/spacing and the angle convention of
  `OpticalLattice`; the eightfold quasicrystal is `StandingWaves(V₀, (0:3) .* (π / 4))`.
  `periods` takes the greatest common divisor of the components of 2Gₖ along each axis by the
  Euclid algorithm and tolerances of `OpticalLattice`, so the exact quasicrystal reports no
  period and `System` refuses it.
- **The box.** The quasicrystal runs as a rational approximant: the user writes the diagonal
  wave vectors as π(p/q)(1, ±1)/a and the box of side q·a (or a multiple of the reported
  period). ADR 0023 stands: no seam. Production runs use the Pell approximants 12/17 and
  29/41, where δ is 0.17 % and 0.03 %; the paper's sizes 10, 14 and 20a are reproduced with
  7/10, 5/7 and 7/10 at δ = 1.0 %.
- **The symmetry test.** The approximant keeps the fourfold rotations and the mirrors about
  the origin exactly and breaks only the eightfold rotation, by δ. A claim of spontaneous
  eightfold breaking (the N = 52 and 60 Mott lobes) compares approximants with δ of opposite
  sign, 12/17 (p√2/q < 1) and 29/41 (> 1), or 7/10 and 5/7 at the paper's sizes: a
  configuration that is selected spontaneously does not follow the sign of δ, and its
  blinking between partners survives as δ shrinks.

## Why the approximant and not the seam

- **Local faithfulness.** A uniform shift of the phases of the diagonal waves maps the
  quasicrystal onto one locally indistinguishable from it (a phason shift), so the approximant
  is locally the quasicrystal at a slowly varying phason: every well, barrier and tunnelling
  path in it is one the quasicrystal has, to a phase error of π|p/q - 1/√2|/a per unit length.
  What it loses is the order beyond q·a, which a box of q·a cannot hold anyway. A seam keeps
  the exact pattern inside but adds, along two lines of length L, a potential step of order
  V₀ that no quasicrystal has.
- **Size of the defect.** The seam perturbs a strip of about one spacing on each side of two
  lines, 4a/L of the box: 40 % at 10a and 20 % at 20a. The Mott plateaus N = 8, 16, 24 and 40
  count sites in the box, and the Bose glass is governed by rare deep sites, so wells created
  or destroyed at the seam shift both directly.
- **The estimators.** Every winding of a path crosses the boundary, so a seam places the
  superfluid fraction from winding, the order parameter of the superfluid to Bose glass
  transition, where the potential is least like the quasicrystal. The approximant is a true
  torus and the winding estimator reads the bulk.
- **The action.** A discontinuous V has no gradient on the seam, so the Takahashi-Imada action
  is undefined there, and the primitive action converges more slowly than τ² across a step.
  The exact finite-M tests of every potential rest on a smooth V.
- **Control.** The bias of the approximant is a number, δ, that shrinks along the Pell
  sequence and changes sign between its members, so its effect is measured. The seam is fixed
  by L, and its effect is not separable from finite size.

The seam has one advantage: near the origin it keeps the exact eightfold pattern, while the
approximant splits partners related only by the eightfold rotation by up to about
V₀ π r|p/q - 1/√2|/a at radius r, 0.11 V₀ at r = 5a for 7/10 and 0.019 V₀ for 12/17. For
the symmetry question at the paper's sizes this bias is not small, which is why the decision
prescribes the comparison of approximants of opposite δ rather than trusting a single box.
A square periodic box breaks the eightfold symmetry to a fourfold one in either option.

## Considered and not adopted

- **A seam, allowed by a flag on `System`.** For the reasons above, and it would undo ADR
  0023, whose reason (a seam is a different physical system) is the physics here.
- **Rescaling every wave to the box.** The ratio of the diagonal to the axis components is
  irrational, so no common rescaling makes both fit; and ADR 0023 rejects changing the
  lattice silently to suit a numerical parameter.
- **A dedicated eightfold or approximant constructor.** The approximant is four wave vectors
  that the user writes, and the choice of p/q is a decision of the study, not a default the
  package should hide. The docstring shows it.
- **An incoherent mode of `OpticalLattice`.** The two patterns are different physics, and a
  flag that changes the meaning of the beams would be a Bool for control flow.
- **Aligned collections of amplitudes and wave vectors**, the shape of
  `OpticalLattice(depth, kx, ky)`. Each amplitude belongs to its wave (no parallel
  arguments); the pair keeps them together.
- **A wave-vector matrix with one depth.** The bichromatic quasiperiodic lattices of the
  one-dimensional counterpart (Yao et al., PRL 125, 060401 (2020)) need one amplitude per wave.

## Consequences

- `StandingWaves` is exported, covered by the potential contract test, the allocation gate,
  one kernel benchmark and the workload `quasicrystal_N4_M8` (the 5/7 approximant under
  Takahashi-Imada), and tested against the transfer matrix in one and two dimensions under
  both actions (test/scenarios/standing_waves_one_particle.jl).
- No existing recorded result changes.
