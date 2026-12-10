# 0075. Keep the squared pair-table accuracy limits explicit

**Status:** Accepted

## Context

`PairPotentialInteraction` tabulates the pair propagator of a potential cut off at `rmax`.
It sums partial waves up to a global channel count and interpolates the action and its
τ-derivative over a finite radial and angular grid. Three limits remain in #145: there is no
tail correction for a potential beyond `rmax`; each channel uses the same radial grid and
channel count rather than a channel-specific radial cutoff; and the helium table's partial-wave
sum loses absolute accuracy near the angle cutoff, `t = 20`.

PR #210 smooths the action and derivative where an angular node crosses the cutoff. That fixes
the discontinuity in the τ-derivative, but it does not improve the absolute accuracy of the
partial-wave sum near the cutoff. Changing the interpolation or its derivative alone cannot
close that accuracy gap.

## Decision

- Keep `rmax` as the explicit cutoff of the represented potential. Do not add a generic tail
  correction: it would change the interaction represented by the table and needs a separate
  derivation for each potential and its boundary conditions.
- Keep the shared radial grid and global channel range until a channel-specific truncation has
  a bound on its effect on the pair action and derivative and a measured end-to-end benefit.
  Dropping channel contributions without that bound changes the finite-τ propagator.
- Keep the helium near-cutoff accuracy limitation open. A fix must compare the table against a
  converged partial-wave and angular reference over `17.5 ≤ t ≤ 20`, and verify its effect on
  finite-τ pair weights. The smooth transition of PR #210 is necessary for derivative
  continuity but is not evidence of absolute accuracy.

These are deferrals, not closed items. #145 remains the tracking issue until each has a
potential-specific correction, a bounded channel truncation, or a validated sum improvement.

## Not adopted

- **A universal analytic tail correction.** The propagator is constructed for the explicitly
  cut potential. A correction derived for one asymptotic tail would not apply to every
  `AbstractPairPotential` and its finite-box images.
- **A heuristic channel cutoff.** The centrifugal suppression depends on radius, time step and
  channel. Without an error bound, dropping channels can change the table while producing an
  apparently converged result at a selected grid.
- **A higher angle cutoff or a smoother continuation as an accuracy fix.** The partial-wave
  terms cancel and their roundoff grows as `exp(t)`; the cutoff cannot simply be moved upward.
  Smoothing ensures continuity at the existing cutoff, but does not correct the sum below it.

## Consequences

The pair table retains its current explicitly truncated-potential semantics and finite-τ
reference. Future corrections must state which potential they apply to and measure their effect
against a converged finite-τ reference. A channel cutoff also needs a benchmark showing that it
reduces total simulation cost at fixed statistical error.
