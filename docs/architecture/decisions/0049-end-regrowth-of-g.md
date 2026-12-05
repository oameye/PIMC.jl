# 0049: GreensFunction averages G(k ≠ 0, t) over regrown worm ends; the uniform mode does not

Status: accepted. Revises the item "Regrowth for `GreensFunction` or `CondensateFraction`"
that 0047 did not adopt, and extends 0039. 0054 applies it to every vector of the momentum
grid with the same candidates.

## Context

0047 averages n(r) over K regrown candidates of each worm end at the gap of one link, an
exact conditional expectation that gained 5 to 8 times at fixed error at M = 4 and about 3 at
M = 64. It left the same idea
for `GreensFunction` and `CondensateFraction` unmeasured, arguing that the gain of n(r) lies in
the multinomial noise of a histogram.

The two estimators differ in what they read from the worm (docs/derivations.md §12.7):

- G(0, gτ) and the condensate fraction read the sector and the gap only. The free propagator
  over the gap is not a factor of the estimator, because the gap links are absent from the
  extended weight; it enters only the acceptance of Close. The conditional expectation over
  the ends is the estimator itself, so a regrowth cannot change a single sample.
- G(k ≠ 0, gτ) of 0039 reads cos(k·(h - t)), which depends on both ends at every gap.

At a gap g the head and the tail are independent given the rest unless their present links
lie on one slice (g = M - 1) and either couple through the pair action or are one link, the
tail before the head. Everywhere else the argument of 0047 holds unchanged at every gap.

## Measurement

200 replicas of 2·10⁶ steps sampled every fifth per system and K, G(k, gτ) at |n| ≤ 2 and every
gap; variance ratio per value against K = 0; run-time ratio from alternated single-threaded
runs of the same workloads on a loaded 12-core machine (load 9 to 12), K = 0 and K = 4 alternated,
median of 7 rounds of 2·10⁶ steps. Efficiency is the variance ratio over the run-time ratio.

| system | time × | k ≠ 0 var ÷ (mean, min) | k ≠ 0 efficiency × (mean, min) | \|n\| = 1 efficiency × (mean, min) | k = 0 var ÷ |
|---|---|---|---|---|---|
| trap on a torus, d = 2, N = 3, M = 6, m̄ = 5 | 1.20 | 17.5, 1.8 | 14.6, 1.5 | 6.6, 1.5 | 1.02 |
| free torus, d = 2, N = 3, M = 4 | 1.29 | 14.2, 1.9 | 11.0, 1.5 | 5.2, 1.5 | 0.96 |
| free ring, N = 3, M = 4 | 1.17 | 11.3, 2.2 | 9.6, 1.8 | 5.0, 1.8 | 1.00 |
| periodic well, N = 3, M = 4 | 1.14 | 11.9, 1.9 | 10.4, 1.7 | 4.5, 1.7 | 0.96 |
| contact g₀ = 3, d = 2, N = 3, M = 4 | 1.16 | 10.0, 0.8 | 8.7, 0.7 | 4.0, 0.85 | 1.14 |
| free torus, d = 2, N = 3, M = 16, `worm_moves` | 1.34 | 4.1, 1.4 | 3.1, 1.08 | 1.4, 1.08 | 0.97 |
| free torus, d = 2, N = 3, M = 64, `worm_moves`, 120 replicas | 1.17 | 1.49, 0.70 | 1.27, 0.60 | 1.00, 0.60 | 1.04 |
| harmonic pairs κ = 10, d = 2, N = 3, M = 4, 400 replicas of 4·10⁵ steps | 1.11 | 10.6, 0.84 | 9.5, 0.76 | 1.8, 0.76 | 0.98 |

The minima of the two interacting cases are the gap M - 1, which is not regrown there and pays
the run time alone; over the regrown gaps their minimum efficiencies are 4.9 and 1.8. The
minima at M = 64 are the scatter of 120 replicas over 189 values: pooled over the gaps the
variance falls by 1.14 at |n| = 1, 1.33 at |n|² = 2 and 1.88 at |n| = 2 (and by 1.03 at k = 0,
where nothing can change), so at 1.17 times the run time the regrowth breaks even at the
lowest shell of a long chain (efficiency 0.98) and wins above it (1.14 and 1.6). The gain grows with |k|, up
to 42 in variance at |n| = 2, and falls with the length of the open chain. K = 16 divides the
variance further (64 to 176 on average over the regrown values of the M = 4 and 6 systems) at
1.5 to 2.2 times the run time, and loses at |n| = 1 on the M = 16 chain (efficiency 0.87).

**Dependence on K and M.** With the final code and the moves of `worm_moves`, every replica run
at K = 0, 1, 2, 4 and 8 in a shuffled order on a shared node, N = 3 free bosons, L = 2.5,
β = 1, |n| ≤ 2, 2·10⁶ steps sampled every fifth (200 replicas on the ring, 111, 80 and 63 on
the torus at M = 4, 16 and 64). Efficiency at K = 4, mean over the k ≠ 0 values and pooled
over the gaps per shell, and in brackets the K with the best pooled efficiency at |n| = 1:

| system | M | time × | mean k ≠ 0 | \|n\| = 1 pooled | \|n\| = 2 pooled |
|---|---|---|---|---|---|
| free ring | 4 | 1.28 | 10.2 | 3.19 (K = 8: 4.08) | 5.78 |
| free ring | 16 | 1.21 | 3.96 | 1.57 (K = 4) | 5.76 |
| free ring | 64 | 1.11 | 1.36 | 1.06 (K = 1: 1.12) | 1.63 |
| free torus d = 2 | 4 | 1.43 | 9.66 | 2.55 (K = 4) | 3.56 |
| free torus d = 2 | 16 | 1.33 | 3.01 | 1.27 (K = 2: 1.42) | 4.13 |
| free torus d = 2 | 64 | 1.17 | 1.28 | 0.98 (K = 1: 1.04) | 1.58 |

At |n| = 1 on long chains every K is within a tenth of break-even (0.89 to 1.12 at M = 64);
fewer candidates gain slightly more there and less at |n| = 2, and K = 8 loses there (0.89 on
the torus). On short chains and at |n| = 2 K = 4 is the best or close to it.

A bias check over 1002 replicas at K = 4 (one boson in the periodic well, three free bosons
on the square torus) found every value within 1.6 errors of the exact finite-M one.

## Decision

- **`GreensFunction(s, moves; nmax, regrowths = 4)`** averages every k ≠ 0 value over the
  candidates of 0047, at every gap where the ends are independent, and keeps the stored ends
  where they are not. One set of candidates serves all shells: the double sum factorises into
  (Σᵢ aᵢ e^{ik·xᵢ})(Σⱼ bⱼ e^{ik·yⱼ})*, linear in K.
- **One implementation.** The candidates, their draws and weights are one internal type,
  `EndCandidates`, filled by `regrow_ends!`, which both `GreensFunction` and
  `OneBodyDensityMatrix` own. At the gap of one link the ends are always independent, so n(r)
  is unchanged to the bit.
- **The uniform mode is not regrown.** With `nmax = 0` the estimator holds no candidates,
  draws nothing and reads neither the ends nor the plane waves, so it skips the predecessor
  scan of the head and keeps the arithmetic of 0039 to the bit; the keyword is accepted for
  uniform construction. With `nmax > 0` the k = 0 row is computed with the other shells from
  the candidates, and (Σᵢ aᵢ)(Σⱼ bⱼ) is one up to rounding: it equals the `nmax = 0` value to
  10⁻¹² relative with regrowths and to the bit with `regrowths = 0`.
- **`CondensateFraction` has no `regrowths` keyword**: its estimator reads the gap only, and
  the keyword would have no effect.
- **K = 4 by default, for every M**, the same default as n(r) in 0047. It wins by an order of
  magnitude on short open chains and at large |k|, never loses more than the scatter of the
  replicas pooled per shell, and breaks even at the lowest shell of a chain of 64 beads, where
  `regrowths = 0` saves the 11 to 17 % of run time that every observable of the run pays.
  K = 1 or 2 would gain a tenth more at |n| = 1 on long chains and lose at |n| = 2 and on
  short chains; a default that depends on M or on the shells measured would tie the cost of
  the estimator to the discretisation for that tenth. One default for both estimators keeps
  one meaning of `regrowths`.

## Not adopted

- **Regrowth of the uniform mode or the condensate fraction.** The identity, at the cost of
  2K draws per sample. The same holds for any reweighting of the gap propagator: it is not a
  factor of the estimator.
- **Joint candidates at g = M - 1 with a pair interaction**, weighting every pair of
  candidates with the pair action between their two links. Exact, but the weights no longer
  factorise, so the cost is quadratic in K, for one gap of m̄.
- **K = 16**: see the measurement.
- **K = 1 or 2, or a K that falls with M**: a tenth more at |n| = 1 on long chains, less at
  |n| = 2 and on short chains (table above).
