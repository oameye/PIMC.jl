# 0051: The scalar error keeps the maximum over binning levels

Status: accepted

## Context

`estimate` of a `BinningAccumulator` (and of a `RatioAccumulator`) reports the largest naive standard error over level 1 and the levels that hold at least 32 blocks (derivations §16, ADR 0024). PR #102 read a mean squared pull of 0.56 to 0.60 in the combined pull test (ADR 0036) as errors about 29 % too large and attributed it to the maximum. ADR 0042 (#118) replaced the levels by batch means over 32 to 63 blocks and found the errors 2 to 5 % smaller and every pull variance higher. A plateau estimate over the levels had not been tried. A smaller calibrated error would give every exact comparison more power and make a stopping rule (`Until`, ADR 0029) stop earlier.

Adoption rule: the candidate must give smaller errors while its pull variance stays at or below that of the maximum within noise, and runs with few effective samples must report no smaller an error than they do now (ADR 0024).

### Candidates

Each candidate reads the same per-level block variances that the accumulator already holds, so no candidate changes the chain or the memory. Write e_l = √(v_l/k_l) for level l with k_l blocks, taken over level 1 and the levels with k_l ≥ 32.

- **maximum** (main): max_l e_l.
- **maximum over k ≥ 64**: the same maximum over level 1 and the levels with at least 64 blocks (fewer noisy levels).
- **most certain level**: the e_l of the level whose lower bound e_l (1 - 1/√(2(k_l - 1))) is largest. A level beats a higher one unless the higher one is above it by more than its own uncertainty.
- **plateau, Flyvbjerg-Petersen style**: for independent block means the ratio r_l = e²_{l+1}/e²_l has mean 1 and standard deviation 1/√k_{l+1}, independently across levels. The plateau starts at the lowest level j above which every (r_l - 1)√k_{l+1} < 1; the error is e_{j+1}, one level past the start, as is common practice.
- **automatic window, Sokal style**: the first level whose block length is at least 25 s_l, with s_l = n e_l²/σ² the statistical inefficiency it implies (block ≥ 50 τ_int); the maximum when no level qualifies.
- **1/b extrapolation**: the blocked variance approaches its plateau as 1 - c/b in the block length b, so 2e²_{j+1} - e²_j removes the leading term (Richardson) at the plateau level j of the detector with threshold 2.

Six more variants (thresholds 2 instead of 1, no shift, a window of 10 τ_int, the maximum over k ≥ 128, a plateau followed by the maximum over k ≥ 128, a lower bound at two standard deviations) behaved as the nearest of the above, only more so; they are omitted from the tables.

### Method

All candidates were computed from one accumulator per run, so every comparison is paired on the same chains. Pull variance is the mean of ((mean - exact)/error)². With K runs its standard error is about √(2/K): 0.022 for K = 4000, 0.045 for K = 1000, 0.07 for K = 400. Paired differences between candidates are far more precise, and their sign is the same in every series below unless stated.

- AR(1) series x' = ϕx + ξ with the exact variance of the mean, 4000 replicas per row; the run length in units of the statistical inefficiency R = (1 + ϕ)/(1 - ϕ).
- The six physical systems of `test/observables/calibration.jl` with their exact finite-M energies, exchange fractions and run lengths (n_eff of a few hundred), with 1000 seeds instead of 100, and the same with ten times the steps and 400 seeds (n_eff of 1000 to 5000). The slowly mixing exchange fraction of the same file (rare `Permute`, 2000 steps) is the unconverged case.
- The stopping rule of `test/observables/stopping_rule.jl` (one particle in the trap, energy below a target fraction of the mean, at least 200 effective samples, chunk 100, first check after 1000 steps), every candidate checked at every chunk of the same chain, at targets of 10 % (4000 seeds), 3 % (4000) and 1 % (1000). Mean stopping steps relative to the maximum, and the pull variance at the stop.

## Measured

AR(1): pull variance, with the mean error over the exact error in brackets.

| ϕ, length | maximum | max over k ≥ 64 | most certain level | plateau | window | 1/b extrapolation |
|---|---|---|---|---|---|---|
| 0, 2048 R | 0.884 (1.067) | 0.913 (1.047) | 0.913 (1.050) | 0.941 (1.036) | 1.032 (0.996) | 0.982 (1.010) |
| 0.5, 1000 R | 0.996 (1.024) | 1.057 (0.992) | 1.012 (1.017) | 1.046 (1.003) | 1.051 (1.004) | 1.052 (1.002) |
| 0.9, 100 R | 1.465 (0.840) | 1.987 (0.717) | 1.465 (0.840) | 1.465 (0.840) | 1.465 (0.840) | 1.425 (0.849) |
| 0.95, 420 R | 1.084 (0.974) | 1.196 (0.924) | 1.090 (0.972) | 1.105 (0.966) | 1.084 (0.974) | 1.063 (0.988) |
| 0.99, 200 R | 1.104 (0.964) | 1.249 (0.899) | 1.112 (0.961) | 1.141 (0.954) | 1.104 (0.964) | 1.102 (0.982) |
| 0.99, 1000 R | 1.023 (1.016) | 1.082 (0.985) | 1.038 (1.010) | 1.071 (0.995) | 1.080 (0.998) | 1.074 (0.997) |
| 0.95, 2000 R | 0.969 (1.038) | 1.016 (1.012) | 0.989 (1.027) | 1.024 (1.009) | 1.074 (0.989) | 1.045 (1.001) |
| 0.9, 10000 R | 0.907 (1.050) | 0.940 (1.030) | 0.928 (1.039) | 0.959 (1.024) | 1.010 (0.992) | 0.989 (1.007) |
| 0.95, 5 R (unconverged) | 14.2 (0.290) | 26.9 (0.209) | 14.2 (0.290) | 14.2 (0.290) | 14.2 (0.290) | 14.2 (0.290) |

Over AR(1) runs at ϕ = 0.9 of every length from 32 to 8192 samples, sorted by the n_eff each candidate reports, the runs above 200 effective samples have a pull variance of 1.18 (maximum), 1.29, 1.20, 1.24, 1.19 and 1.22; below 64 all candidates but the maximum over k ≥ 64 report exactly what the maximum reports.

Physical chains, thermodynamic energies of the six systems pooled: pull variance, with the mean error over that of the maximum in brackets.

| runs | maximum | max over k ≥ 64 | most certain level | plateau | window | 1/b extrapolation |
|---|---|---|---|---|---|---|
| calibration lengths, 6000 runs | 1.045 | 1.142 (0.956) | 1.055 (0.996) | 1.080 (0.985) | 1.056 (0.996) | 1.069 (0.997) |
| ten times longer, 2400 runs | 0.930 | 0.969 (0.980) | 0.949 (0.991) | 0.980 (0.976) | 1.030 (0.952) | 1.004 (0.966) |
| unconverged exchange fraction, 992 runs | 21.4 | 35.5 (0.724) | 21.4 (1.000) | 21.4 (1.000) | 21.4 (1.000) | 21.5 (1.000) |

At the calibration lengths, the 13 converged series (energies, virial energies, exchange fractions) of the maximum have pull variances from 0.93 to 1.31; the most certain level, the plateau and the maximum over k ≥ 64 are above the maximum in every one of them. The 1/b extrapolation is above it in the energies and below it in some virial energies and exchange fractions, where it gives larger errors than the maximum. At ten times the length every candidate is above the maximum in all 14 series.

Stopping rule: mean steps to the stop relative to the maximum, and the pull variance at the stop.

| target | maximum | max over k ≥ 64 | most certain level | plateau | window | 1/b extrapolation |
|---|---|---|---|---|---|---|
| 10 % (median 3300 steps, n_eff near the floor of 200) | 1 / 1.070 | 0.869 / 1.207 | 0.986 / 1.083 | 0.966 / 1.130 | 1.000 / 1.070 | 0.961 / 1.183 |
| 3 % (median 39100 steps, n_eff ≈ 2000) | 1 / 0.961 | 0.949 / 0.994 | 0.975 / 0.984 | 0.935 / 1.034 | 0.903 / 1.097 | 0.898 / 1.081 |
| 1 % (median 368700 steps, n_eff ≈ 2·10⁴) | 1 / 0.881 | 0.967 / 0.919 | 0.961 / 0.942 | 0.932 / 1.002 | 0.890 / 1.012 | 0.894 / 1.024 |

What the measurements show:

(i) **The maximum is conservative only on long runs, and only by 3 to 7 %.** Its error is 4 to 7 % above the exact one at 2000 R and beyond (pull variance 0.88 to 0.97), 3 to 5 % above it on the physical chains at n_eff of a few thousand (pooled 0.93), and calibrated or slightly small at n_eff of a few hundred (AR(1) 0.97 to 0.99 of the exact error, pooled physical pull variance 1.045). At n_eff ≈ 450 even the top level still lies below the plateau, since blocking approaches it as 1 - c/b: for ϕ = 0.95 the top level of 16380 samples is 2.9 % low, and the maximum reads 2.6 % low. No level is above the plateau there, so taking the maximum costs nothing.

(ii) **Every candidate that lowers the error raises the pull variance in step with it.** In no row of any table does a candidate give smaller errors at an equal or lower pull variance than the maximum: the noise of the error is not reduced, only its level. The gain therefore exists only where the maximum is conservative, at n_eff of a few thousand and more, where the plateau and extrapolation candidates reach pull variances near 1 and stopping runs 7 to 11 % shorter at a 1 % target.

(iii) **The candidates that capture that gain overshoot where the stopping rule and the tests operate.** At n_eff of a few hundred to 2000 they lower errors that are already calibrated or small: the window and the extrapolation reach 1.05 to 1.08 on AR(1) at 1000 to 2000 R and 1.08 to 1.10 at the 3 % stop, the plateau 1.13 and the extrapolation 1.18 at the 10 % stop, against 1.07 for the maximum. The only candidate that stays within noise of the maximum everywhere, the most certain level, gains 1 to 4 % in steps.

(iv) **Unconverged runs are untouched by the plateau candidates.** With no plateau they fall back to the top level and report the error and n_eff of the maximum (identical pulls at 5 R and on the rare-`Permute` chains). The maximum over k ≥ 64 makes them far worse (pull variance 14 to 27 at 5 R) and lifts their n_eff above 64, so ADR 0024's signal would no longer separate them.

(v) **The low mean square of the combined pull test is not the maximum.** Most comparisons of the suite rest on a few hundred effective samples, where the maximum is calibrated (i), and at its most conservative the maximum gives a pull variance of 0.88. The 0.56 over 87 pulls in CI (2.9 standard errors below 1) therefore comes mostly from elsewhere; this decision does not identify the source.

## Decision

- The scalar error stays the largest naive error over level 1 and the levels with at least 32 blocks, and n_eff stays σ²/error². `src/accumulator.jl` is unchanged, and so are every reported error and effective sample size.
- No candidate meets the adoption rule. Each candidate that captures the 3 to 7 % of the long runs lowers errors in the regime of a few hundred to 2000 effective samples, where the maximum is already calibrated, and makes the stopping rule's error too small. The one candidate that keeps calibration gains 1 to 4 %, which does not pay for a second rule in the accumulator.

Not adopted:

- **Plateau detection over the levels** (Flyvbjerg-Petersen practice, with or without one extra level). Pull variance 1.13 at the 10 % stop and above the maximum in all 14 physical series at calibration length; 7 % shorter runs only at a 1 % target.
- **An automatic window in τ_int** (Sokal, Madras-Sokal, as emcee uses, applied to the blocked inefficiency since the accumulator holds no autocorrelation function). It equals the maximum at short runs but reaches 1.07 to 1.10 on AR(1) at 1000 to 2000 R and at the 3 % stop.
- **The 1/b (Richardson) extrapolation of the plateau.** It is the best calibrated at n_eff ≈ 450 on AR(1) (it raises the error there), but its error is noisier, and the stop selects on that noise: 1.18 at the 10 % stop.
- **The maximum over levels with at least 64 or 128 blocks.** Too small an error at every run length below 1000 R, and unconverged runs report n_eff above the ADR 0024 band.
- **The level of largest lower bound.** Calibrated within noise of the maximum, but 1 to 4 % shorter stopping runs and 0.4 to 1 % smaller errors.
- **Batch means** for scalars: measured in ADR 0042, worse calibrated than the maximum.

## Consequences

- PR #102's estimate of 29 % conservative errors does not hold for the blocking itself: the maximum is at most 7 % conservative, on runs of thousands of effective samples. ADR 0036 keeps its one-sided χ² test; the reason it gives (errors too large on long runs) holds only in part, and the source of the low mean square stays open.
- A new candidate must beat these tables on the same chains: smaller errors with the pull variance of the maximum at n_eff of a few hundred and at the 10 % stop.
