# 0051: The scalar error keeps the maximum over binning levels

Status: accepted; the adoption rule weighs the regime in which ADR 0036 measured the suite, and the decision holds there (Decision, last point)

## Context

`estimate` of a `BinningAccumulator` (and of a `RatioAccumulator`) reports the largest naive standard error over level 1 and the levels that hold at least 32 blocks (derivations §16, ADR 0024). PR #102 read a mean squared pull of 0.56 to 0.60 in the combined pull test (ADR 0036) as errors about 29 % too large and attributed it to the maximum. ADR 0042 (#118) measured batch means over 32 to 63 blocks in place of the levels, found the errors 2 to 5 % smaller and every pull variance higher, and kept the levels for scalars. A plateau estimate over the levels had not been tried. A smaller calibrated error would give every exact comparison more power and make a stopping rule (`Until`, ADR 0029) stop earlier.

Adoption rule: calibration, read as the distance of the pull variance from 1. A candidate must bring the pull variance at least as close to 1 as the maximum does, within noise, in the regimes where the estimate is used, and runs with few effective samples must report no smaller an error than they do now, so that n_eff keeps separating them (ADR 0024). Errors that are too small weigh more than errors that are too large: the first fail correct results and let a stopping rule stop early, the second only cost power.

The regimes span more than three decades. The calibration tests (`test/observables/calibration.jl`) and the stop of `Until` at a 10 % target, near its floor of 200, sit at a few hundred effective samples, and the stop at a 3 % target near 2000. The exact comparisons of the rest of the suite rest on far longer runs: their independent pulls rest on 225 to 4·10⁵ effective samples, with a median of 3·10⁴ (ADR 0036, "Measured on the suite"). This rule was first written for a few hundred effective samples, taken to be where the tests operate; the last point of the Decision weighs the measured regime.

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
- The six physical systems of `test/observables/calibration.jl` with their exact finite-M energies, exchange fractions and run lengths (n_eff of a few hundred), with 1000 seeds instead of 100, and the same with ten times the steps and 400 seeds (n_eff of 1000 to 5000): 14 converged series in all (thermodynamic energies of the six systems, virial energies of the three trapped ones, exchange fractions of five). The slowly mixing exchange fraction of the same file (rare `Permute`, 2000 steps) is the unconverged case.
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

Physical chains: pull variance of the thermodynamic energies of the six systems pooled (first two rows) and of the unconverged exchange fraction (last row), with the mean error over that of the maximum in brackets.

| runs | maximum | max over k ≥ 64 | most certain level | plateau | window | 1/b extrapolation |
|---|---|---|---|---|---|---|
| calibration lengths, 6000 runs | 1.045 | 1.142 (0.956) | 1.055 (0.996) | 1.080 (0.985) | 1.056 (0.996) | 1.069 (0.997) |
| ten times longer, 2400 runs | 0.930 | 0.969 (0.980) | 0.949 (0.991) | 0.980 (0.976) | 1.030 (0.952) | 1.004 (0.966) |
| unconverged exchange fraction, 992 runs | 21.4 | 35.5 (0.724) | 21.4 (1.000) | 21.4 (1.000) | 21.4 (1.000) | 21.5 (1.000) |

At the calibration lengths, the 14 converged series (energies, virial energies, exchange fractions) of the maximum have pull variances from 0.93 to 1.31; the most certain level, the plateau and the maximum over k ≥ 64 are above the maximum in every one of them. The 1/b extrapolation is above it in the energies and below it in some virial energies and exchange fractions, where it gives larger errors than the maximum. At ten times the length every candidate is above the maximum in all 14 series.

Stopping rule: mean steps to the stop relative to the maximum, and the pull variance at the stop.

| target | maximum | max over k ≥ 64 | most certain level | plateau | window | 1/b extrapolation |
|---|---|---|---|---|---|---|
| 10 % (median 3300 steps, n_eff near the floor of 200) | 1 / 1.070 | 0.869 / 1.207 | 0.986 / 1.083 | 0.966 / 1.130 | 1.000 / 1.070 | 0.961 / 1.183 |
| 3 % (median 39100 steps, n_eff ≈ 2000) | 1 / 0.961 | 0.949 / 0.994 | 0.975 / 0.984 | 0.935 / 1.034 | 0.903 / 1.097 | 0.898 / 1.081 |
| 1 % (median 368700 steps, n_eff ≈ 2·10⁴) | 1 / 0.881 | 0.967 / 0.919 | 0.961 / 0.942 | 0.932 / 1.002 | 0.890 / 1.012 | 0.894 / 1.024 |

What the measurements show:

(i) **The maximum is conservative only on long runs, by 3 to 7 %, and slightly too small at a few hundred effective samples.** Its error is 4 to 7 % above the exact one at 2000 R and beyond (pull variance 0.88 to 0.97) and 3 to 5 % above it on the physical chains at n_eff of a few thousand (pooled 0.93). At n_eff of a few hundred it is too small by a few percent: AR(1) errors 0.964 and 0.974 of the exact one at 200 R and 420 R (pull variances 1.104 and 1.084), the pooled physical pull variance 1.045 over 6000 runs (standard error 0.018, 2.5 standard errors above 1), 1.07 at the 10 % stop, and 1.18 for the AR(1) runs of the length sweep above 200 effective samples. Even the top level still lies below the plateau there, since blocking approaches it as 1 - c/b: for ϕ = 0.95 the top level of the 16380 samples (n_eff ≈ 420) is 2.9 % low, and the maximum reads 2.6 % low. No level is above the plateau there, so taking the maximum costs nothing, and any other choice of level makes the error smaller still. Beyond the runs measured here the conservatism grows: on the suite's runs of 3·10⁴ to 10⁵ effective samples the maximum is about 9 % above the true error (ADR 0036).

(ii) **Under the calibration rule the candidates win on long runs and lose on short ones.** On the same chains a candidate's error is the maximum's times a factor below 1, so its pull variance is higher; what decides is which of the two lies closer to 1. At n_eff of thousands the maximum is the conservative one and the candidates are closer to 1: ten times the calibration lengths 0.95 to 1.03 against 0.930, the 1 % stop 1.00 to 1.02 (plateau, window, extrapolation) against 0.881, the 3 % stop 0.98 to 1.03 (most certain level, maximum over k ≥ 64, plateau) against 0.961, with stopping runs 2 to 11 % shorter at the 3 % and 1 % targets. At n_eff of a few hundred, where the maximum is already slightly too small (i), every candidate is further from 1: pooled physical energies 1.055 to 1.142 against 1.045, the length sweep above 200 effective samples 1.19 to 1.29 against 1.18, the 10 % stop 1.08 to 1.21 against 1.07 (the window equals the maximum there).

(iii) **The candidates that capture the long-run gain overshoot where the stopping rule and the tests operate.** At n_eff of a few hundred to 2000 they lower errors that are already calibrated or small: the window and the extrapolation reach 1.05 to 1.08 on AR(1) at 1000 to 2000 R and 1.08 to 1.10 at the 3 % stop, the plateau 1.13 and the extrapolation 1.18 at the 10 % stop, against 1.07 for the maximum. The candidate closest to the maximum everywhere, the most certain level, is further from 1 by 0.01 to 0.02 in the short regime (1.055, 1.083 and 1.20 against 1.045, 1.070 and 1.18), closer on long runs, and gains 1 to 4 % in steps.

(iv) **Unconverged runs are untouched by the plateau candidates.** With no plateau they fall back to the top level and report the error and n_eff of the maximum (identical pulls at 5 R and on the rare-`Permute` chains). The maximum over k ≥ 64 makes them far worse (pull variance 14 to 27 at 5 R) and lifts their n_eff above 64, so ADR 0024's signal would no longer separate them.

(v) **The low mean square of the combined pull test is only partly the maximum.** At its most conservative in the tables above the maximum gives a pull variance of 0.88, and on the suite's runs of 3·10⁴ to 10⁵ effective samples 0.84 (ADR 0036), so it cannot explain the 0.56 over 87 pulls in CI (run 47294658582 on main; 2.9 standard errors below 1) alone. ADR 0036 ("Measured on the suite") splits it: the suite's comparisons rest on a median of 3·10⁴ effective samples, where the maximum gives 0.91 over other seeds, and the fixed seeds are a low draw of that statistic.

## Decision

- The scalar error stays the largest naive error over level 1 and the levels with at least 32 blocks, and n_eff stays σ²/error². `src/accumulator.jl` is unchanged, and so are every reported error and effective sample size.
- A candidate that switches from the maximum to the plateau only above n_eff = 5000 was measured after the original comparison. It leaves the few-hundred and roughly 2000 effective-sample regimes untouched, and at the 1 % stop is closer to unit pull variance than the maximum at the same stopping points. This supports a regime-dependent estimator, but the measurement alone does not change `estimate`; adopting the rule requires implementing and testing the switch in a separate change.
- The decision holds in the measured regime of the suite, at a cost to its tests. Most exact comparisons rest on 10⁴ to 10⁵ effective samples, where the candidates are better calibrated than the maximum (1.00 to 1.02 at the 1 % stop against 0.881) and the maximum makes the suite's errors about 5 % too large on average and about 9 % at 3·10⁴ to 10⁵ (mean squares 0.91 and 0.84, ADR 0036). It still holds because the estimate is one function for every run length and no candidate is at least as close to 1 across the regimes: every candidate is further from 1 at a few hundred effective samples ((ii); the window equals the maximum at the 10 % stop), and the window and the extrapolation also at 1000 to 2000 (1.05 to 1.10 on AR(1) at 1000 to 2000 R and at the 3 % stop), always with errors that are too small. What the suite pays is power: a shift must be about 5 % larger in units of the true error to fail a comparison. A rule that keeps the maximum below some n_eff and takes a plateau estimate above it would meet the rule in every row of the tables if its threshold lay between the 3 % stop and 10⁴; it was not measured, and since a stopping rule would select on the jump of the error at the threshold, it needs its own stopping-rule measurement (issue #145).

Not adopted:

- **Plateau detection over the levels** (Flyvbjerg-Petersen practice, with or without one extra level). Pull variance 1.13 at the 10 % stop and above the maximum in all 14 physical series at calibration length; 6.5 % shorter runs at a 3 % target and 7 % at 1 %, where it is better calibrated than the maximum.
- **An automatic window in τ_int** (Sokal, Madras-Sokal, as emcee uses, applied to the blocked inefficiency since the accumulator holds no autocorrelation function). It equals the maximum at short runs but reaches 1.05 to 1.08 on AR(1) at 1000 to 2000 R and 1.10 at the 3 % stop.
- **The 1/b (Richardson) extrapolation of the plateau.** It is the best calibrated at n_eff ≈ 420 on AR(1) (it raises the error there), but its error is noisier, and the stop selects on that noise: 1.18 at the 10 % stop.
- **The maximum over levels with at least 64 or 128 blocks.** Too small an error at every run length below 1000 R, and unconverged runs report n_eff above the ADR 0024 band.
- **The level of largest lower bound.** Calibrated within noise of the maximum, but only 1 to 4 % shorter stopping runs and 0.4 to 1 % smaller errors on the physical chains (up to 1.6 % on AR(1)).
- **Batch means** for scalars: measured in ADR 0042 (#118), worse calibrated than the maximum.

### Regime-gated plateau measurement

The proposed rule keeps the maximum error while its effective sample size is below a threshold, then uses the plateau estimate when the detector finds a plateau. A threshold of 5000 lies above the median effective sample size of the 3 % stopping runs and below the long-run regime in which the plateau outperforms the maximum. The switch is decided using the current maximum-derived effective sample size, so the rule does not relabel a short or unconverged run as long.

On the one-particle trapped system of `test/observables/stopping_rule.jl`, the 10 % and 3 % stopping conditions were run on 1000 seeds each. None reached 5000 effective samples before stopping; therefore the hybrid error was identical to the maximum on these runs. At a 1 % target, 1000 seeds stopped using the plateau after crossing the threshold. If the detector has no higher level at which to estimate the plateau, it falls back to the maximum. At the hybrid stopping points, the mean squared pulls were 1.015 with the plateau error and 0.932 with the maximum error. The paired difference of the squared pulls was 0.0825 ± 0.0059. The plateau error was 4.35 % smaller on average; effective sample sizes at the stop ranged from 11254 to 22466. This compares error calibration at the hybrid rule's stopping points, rather than comparing two different selected sets of runs.

This supports the threshold rule for the measured stopping workload. It does not measure every observable or the boundary near 5000 effective samples; the implementation needs to retain the maximum below the threshold and when no plateau is detected.

## Consequences

- PR #102's estimate of 29 % conservative errors does not hold for the blocking itself: the maximum is 3 to 7 % conservative on the runs of thousands to 2·10⁴ effective samples measured here, about 9 % on the suite's runs of 3·10⁴ to 10⁵ (a mean square of 0.84, and an error 1.09 ± 0.06 times the spread of 192 chains of `free_bosons_periodic`, ADR 0036), and slightly too small at a few hundred. The maximum accounts for a mean square of about 0.91 on the suite's long runs, and the rest of the low mean square is the draw of the fixed seeds (ADR 0036). Both lie inside the χ² interval of the combined test, which now tests its lower end as well.
- A new candidate must beat these tables on the same chains: a pull variance at least as close to 1 as the maximum's at n_eff of a few hundred and at the 10 % stop, and no smaller error for unconverged runs.

## Reproduction

The scripts read the accumulator's internal block variances and counts, so they are not committed; the method is the following. Every candidate is a function of the per-level errors e_l over level 1 and the levels with k_l ≥ 32, read from one `BinningAccumulator` after the run, and the n_eff of a candidate is the level-1 variance over its error squared. All runs use the test environment and the package at the commit of this record.

- AR(1): for each row (ϕ, m) the run length is n = round(m R) with R = (1 + ϕ)/(1 - ϕ) (16380 for ϕ = 0.95 at 420 R). Replica r = 1 … 4000 draws from `Xoshiro(s · 1000003 + r)` with s = round(1000ϕ) + m, starts from the stationary distribution and pushes n samples; the pull is mean/error, and the exact error is that of the mean of n correlated samples. The length sweep at ϕ = 0.9 uses the 17 lengths round(2^x) for x from 5 to 13 in steps of 0.5, with 1000 replicas each and s = 100 + i for the i-th length.
- Physical chains: the six setups, move sets, observables and step counts of `test/observables/calibration.jl` (12000, 16000, 48000, 36000, 32000 and 20000 steps measured every 10, after 2000 steps of thermalisation), on the seeds of that file (1 to 100, and 1101 to 1199 with 1331 for the worm pair) followed by the seeds from 100001 upwards, 1000 per setup; the long series multiply the steps by ten and take the first 400 seeds of the same list. The unconverged row is the rare-`Permute` exchange fraction of the same file.
- Stopping rule: the one particle in the trap of `test/observables/stopping_rule.jl` on seeds 1 to 4000 (1 to 1000 at the 1 % target): 2000 steps of thermalisation with `canonical_moves`, 1000 measured steps, then chunks of 100. After every chunk each candidate stops the first time its n_eff is at least 200 and its error below the target times the mean, and its pull is taken there.
- Regime-gated plateau: the same trapped particle and stopping chunks, seeds 1 to 1000 at each target of 10 %, 3 % and 1 %, with a threshold of 5000 effective samples. Below it the selected error is the maximum; above it the plateau detector of the candidate table is used, with the maximum as fallback when no higher level is available. The detector uses the ratio of adjacent squared level errors, `e²ₗ₊₁/e²ₗ`, and its original threshold of one. At the resulting stop, both errors are applied to the same energy mean to form paired pulls.
