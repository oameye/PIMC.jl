# 0047: OneBodyDensityMatrix averages over regrown worm ends

Status: accepted. Revises the end-regrowth item that 0031 did not adopt.

## Context

`OneBodyDensityMatrix` binned the stored head-tail distance of worms with a gap of one link
(0031). One sample fills one bin, so most of the variance of n(r) is the multinomial noise of
the histogram. 0031 left a regrowth of the worm ends as a variance reduction "if the histogram
is too noisy in practice", and #105 deferred it.

Given the rest of the configuration, the head depends only on the bead before it and the tail
only on the bead after it, so a conditional expectation over redrawn ends is an unbiased
replacement of the binned value (docs/derivations.md §12.7).

## Measurement

Prototype on the systems of the n(r) tests, 24 replicas of 400 000 steps sampled every fifth,
variance per bin across replicas and wall time per replica, both against K = 0:

| system | K | variance ÷ | time × | efficiency × (mean over bins, min) |
|---|---|---|---|---|
| free ring, N = 3 | 4 | 8.8 | 1.09 | 8.0, 4.8 |
| free ring, N = 3 | 16 | 11.1 | 1.80 | 6.2, 3.4 |
| free torus d = 2, N = 3 | 4 | 7.6 | 1.07 | 7.2, 2.8 |
| free torus d = 2, N = 3 | 16 | 11.7 | 1.93 | 6.0, 1.5 |
| contact g₀ = 3, torus d = 2, N = 3 | 4 | 8.7 | 1.07 | 8.2, 2.8 |
| optical lattice + harmonic pairs, d = 2, N = 3 | 4 | 8.6 | 1.12 | 7.6, 3.3 |

The two interacting systems weigh each candidate with its potential and pair action; their
means agree with K = 0 within 2.4 standard errors over the ten bins. An earlier prototype
with the tail regrown alone and no weights gave the same order on the free systems.

## Decision

- **Rao-Blackwellised multiple candidates.** At each gap-1 sample, K candidates per end are
  drawn from the free link out of the neighbouring bead, the stored end is candidate 0, and
  every pair of candidates is binned with the product of the normalised weights
  w_i/Σw of the head and the tail (docs/derivations.md §12.7). Unbiased for every K, weights in
  [0, 1].
- **Keyword `regrowths = 4`** on `OneBodyDensityMatrix`, the best measured efficiency;
  `regrowths = 0` is the histogram of the stored ends with the arithmetic of before. One loop
  serves both: K = 0 is not a second implementation.
- **Draws from the system's generator**, as every random draw in the package. Measuring n(r)
  with K > 0 therefore changes the random numbers the moves see afterwards, so two runs with
  and without the estimator are different chains of the same distribution. The golden records
  measure the energy alone and are untouched.

## Not adopted

- **An importance weight w(x)/w(h) against the stored end alone.** Unbiased, but unbounded where
  the stored end has a small weight, which a hard core produces.
- **The self-normalised average over the drawn candidates only**, Σ w_i f_i / Σ w_i without
  the stored end. Biased at finite K.
- **A generator owned by the estimator**, which would keep the chain independent of what is
  measured. It breaks the rule that every draw takes the generator of its system, and a second
  seed would have to be derived and documented for reproducibility.
- **Analytic averages over the Gaussian step.** Exact for free particles only, and the
  integral of a shifted Gaussian over a spherical shell on the torus has no closed form in
  d > 1.
- **K = 16 as the default.** Lower variance, but its (K + 1)² distances and 2K draws cost more
  than they gain on the measured systems.
- **Regrowth for `GreensFunction` or `CondensateFraction`.** The same argument holds at every
  gap, but the measured gain is in the multinomial noise of a histogram. G(k, t) and n₀
  average a smooth function of the worm, and a regrowth there would first need a measurement
  of its own.
