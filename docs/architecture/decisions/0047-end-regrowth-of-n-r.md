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

Prototype on the systems of the n(r) tests, M = 4 (L = 2.5, β = 1, λ = 1/2, ten bins, the
explicit move set of the tests), 24 replicas of 400 000 steps sampled every fifth, variance
per bin across replicas and wall time per replica, both against K = 0:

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

The gain depends on the number of beads. A candidate lies within √(2λτ) per axis of the
neighbouring bead: four bins at M = 4, two at M = 16, one at M = 64. The cost falls with M as
well, since fewer G samples have a gap of one link. Measured with the final code and the moves
of `worm_moves` on the same N = 3 systems at M = 4, 16 and 64: 200 replicas of 2·10⁶ steps,
every fifth sampled (182 on the torus at M = 64, 120 with the contact interaction), each
replica run at K = 0, 1, 2, 4 and 8 in a shuffled order on a shared node. Efficiency (variance
ratio over run-time ratio against K = 0), mean over the ten bins, and at K = 4 the run-time
ratio and the smallest efficiency of a bin:

| system | M | K = 1 | K = 2 | K = 4 | K = 8 | time × at K = 4 | min over bins at K = 4 |
|---|---|---|---|---|---|---|---|
| free ring | 4 | 2.6 | 4.2 | **5.1** | 3.6 | 1.15 | 4.3 |
| free ring | 16 | 2.5 | 3.6 | 4.0 | **5.2** | 1.02 | 2.9 |
| free ring | 64 | 2.5 | 2.9 | 3.2 | **3.5** | 1.006 | 2.3 |
| free torus d = 2 | 4 | 3.4 | 4.9 | 6.4 | **7.8** | 1.17 | 3.7 |
| free torus d = 2 | 16 | 2.9 | 4.4 | **6.3** | 6.2 | 1.02 | 3.5 |
| free torus d = 2 | 64 | 2.2 | 2.8 | 3.4 | **4.1** | 1.005 | 2.3 |
| contact g₀ = 3, d = 2 | 4 | 2.5 | 4.5 | 7.2 | **8.8** | 1.09 | 3.2 |

The contact interaction is outside the validity range of its pair propagator at M ≥ 16 on
this box, so it was measured at M = 4 alone. With these moves the M = 4 gains are lower than
with the explicit moves of the first table (5.1 against 8.0 on the ring), which sample the
worm at another rate; the trend in M does not depend on it. From M = 4 to 64 the efficiency at
K = 4 falls from 5 to 6 to about 3, and no bin at any M gains less than 2.3.

## Decision

- **Rao-Blackwellised multiple candidates.** At each gap-1 sample, K candidates per end are
  drawn from the free link out of the neighbouring bead, the stored end is candidate 0, and
  every pair of candidates is binned with the product of the normalised weights
  w_i/Σw of the head and the tail (docs/derivations.md §12.7). Unbiased for every K, weights in
  [0, 1].
- **Keyword `regrowths = 4`** on `OneBodyDensityMatrix`, for every M. It never loses: on
  every system, M and bin it gains at least 2.3 at fixed error. It is the best K or within a
  quarter of it everywhere measured. K = 8 gains up to 30 % more on five of the seven rows but
  loses 30 % on the free ring at M = 4, and K ≤ 2 is below K = 4 on every row. A default
  that depends on M would win at most those 30 % and make the cost of the estimator depend on
  the discretisation. `regrowths = 0` is the histogram of the stored ends with the arithmetic of
  before. One loop serves both: K = 0 is not a second implementation.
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
  than they gain on the measured systems at M = 4.
- **K = 8, or a K that grows with M.** Up to 30 % more efficient on five rows of the table,
  30 % less on the free ring at M = 4.
- **Regrowth for `GreensFunction` or `CondensateFraction`.** The same argument holds at every
  gap, but the measured gain is in the multinomial noise of a histogram. G(k, t) and n₀
  average a smooth function of the worm, and a regrowth there would first need a measurement
  of its own.
