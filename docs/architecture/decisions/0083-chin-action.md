# 0083: The Chin action, with the canonical moves and the energy estimators first

Status: accepted

## Context

Issue #221 asks for the fourth-order action that DelMaestro's pimc uses by default (GSF). The
Takahashi-Imada action of 0021 is fourth order for the trace only, so the off-diagonal
estimators of the worm (`GreensFunction`, `OneBodyDensityMatrix`, `CondensateFraction`) stay
second order under it. The factorisation of Chin (Phys. Lett. A 226, 344 (1997); Sakkos,
Casulleras and Boronat, J. Chem. Phys. 130, 204109 (2009)) is fourth order as an operator
(docs/derivations.md §23). Its slices alternate between two potential terms, U = (2/3) V +
(2α/9) τ²λ|∇V|² and (4/3) V + (2(1 - α)/9) τ²λ|∇V|², so a bead weight depends on the parity of
its slice, which no earlier action needed.

## Decision

- **Type.** `Chin(; α = 0.0)`, the name of the literature factorisation (the GSF of Sakkos et
  al. is the same family at t₁ = 0). α is a runtime field in [0, 1]; both gradient weights stay
  non-negative. It is exported with `Primitive` and `TakahashiImada`.
- **Slice parity.** `bead_potential(s, x, j)` takes the slice. The parity of the chain position
  is that of the bead index because M is even, which the constructor checks (`ArgumentError`).
  Every call site passes the slice of the bead it weighs, and `new_potential!` takes the chain
  position of its first column. Primitive and Takahashi-Imada ignore it, so their chains are
  bit-identical (the golden files are unchanged).
- **Scope of the first change.** The moves `Displace`, `Reshape` and `Permute`; the estimators
  `ThermodynamicEnergy` and `VirialEnergy` (derived in §23), `PermutationCycles` and the global
  `WindingSuperfluidFraction`, which do not read the potential term. The action refuses
  with an `ArgumentError` an interaction that is not an exact propagator, the
  grand-canonical ensemble (construction), the worm moves (`thermalise!`, `measure!` and
  `to_sector!`), and the position estimators `Density`, `PairDistance`,
  `RotationalSuperfluidFraction` and the local profile of `WindingSuperfluidFraction`
  (`WindingSuperfluidFraction(s, Cells(n))`, which bins beads through `observed_slice`). A
  review found the last and `to_sector!` unguarded; both are refused now, with tests on the
  message.
- **Tests.** Exact finite-M energies from the Gaussian ring with a two-site cell, one-step
  operator accuracy against the Mehler kernel on a grid, stationarity of each canonical move.

## Not adopted

- **Worm moves and the G-sector estimators in the same change.** This is the purpose of the
  action, but the weight of an open worldline and the estimators of §12.7 have to be derived
  for alternating slices and tested against exact results; shipping the moves untested was
  ruled out (#236).
- **A Chin density estimator.** The source argument of §17 suggests weights c_j and shifts
  2d_jτ²λ∇V/c_j; it needs a test against an exact density first (#237).
- **Pair potentials in the primitive approximation.** They need the total force on every
  slice with the weights of the slice (0066, 0068), again with its own tests (#238). The efficiency against the other actions is measured in #239.
- **A symbolic type parameter for the parity.** Problem data stays data (AGENTS.md), and the
  parity is one `isodd`.
