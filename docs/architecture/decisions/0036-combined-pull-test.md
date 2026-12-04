# 0036: The pulls of all comparisons with exact values are tested together

Status: accepted; the low mean squared pull of the suite is explained under "Measured on the suite"

## Context

Every statistical test of the suite compares an estimate with an exact finite-M value through `agrees(est, exact)`, which passes when the pull (estimate - exact)/error lies within four errors (#73). Each comparison is blind to a deviation that is weak but shared: every energy two errors high passes every test. The false-failure probability of the suite was stated nowhere; it grows with the number of comparisons and depends on how well the errors are calibrated (#71, [0024](0024-effective-sample-size.md)).

Three facts constrain a combined test.

- The test files run in separate worker processes under ParallelTestRunner, and each file is self-contained and runs alone.
- Comparisons of one chain are correlated: thermodynamic and virial energy, energy and exchange fraction, the bins of one gap distribution. A χ² over correlated pulls with one degree of freedom per pull has the wrong distribution, which is worse than no test.
- Not every error is a blocked error in the calibrated regime. The means over 12 to 24 replicas of the G-sector fraction and of the head-tail distribution have pulls that follow Student's t, with a variance of 1.1 to 1.2 and tails far heavier than normal at four errors.

## Decision

- **`agrees` records, `test/runtests.jl` combines.** `agrees` keeps its call form and its four-error check. When the environment variable `PIMC_TEST_PULLS` names a directory, an agreeing comparison appends one line to a file of its worker process there: the test file, the innermost test set, `nσ`, the pull, and whether the error is converged. `test/runtests.jl` creates the directory, passes it to the workers through the `env` keyword of ParallelTestRunner, and runs `test_recorded_pulls` on it once the files have passed. A file run alone records nothing and loses nothing: its comparisons still check themselves. A new test file that compares through `agrees` feeds the combined test without further work. `agrees` moves from `references.jl` to `calibration.jl`, which `references.jl` includes, so that the comparison, its record and the statistics of pulls are in one file.
- **A failing comparison is not recorded.** It fails the suite by itself. This also keeps `!agrees(est, wrong)`, which passes only when the estimate is far from the wrong value, out of the pulls without a change at the call sites.
- **One pull per test set enters the combined test**: the first comparison of the set whose error is converged, that is whose estimate states at least 200 effective samples, the regime in which [0024](0024-effective-sample-size.md) found the blocked errors calibrated. The test set is the unit of independence: comparisons in one set are taken as one chain, comparisons in different sets as different chains. The choice reads neither the pulls nor their size. A test set that holds several chains gives away power, never validity. That one test set reads one chain is a review rule; the combined test catches its plainest breach, two sets reading the same estimate, as two equal pulls.
- **The combined test** of the K independent pulls:
  - the mean squared pull lies below the upper end of `variance_interval(K)`, the χ²_K quantile at 3.72 normal deviations widened by the 12 % tolerance for the blocked error. It detects errors that are too small overall. The lower end is not tested: errors that are too large cost power but do not pass a wrong result, and the blocked error, the largest over the binning levels, overstates the true error on long runs (measured below);
  - `unbiased`: the mean pull lies within 3.72/√K of zero. It detects a common bias.

  Both are the functions `test/observables/calibration.jl` already uses. Their χ² quantiles are now exact, from `gamma_inc_inv` of SpecialFunctions, in place of the Wilson-Hilferty approximation; the intervals that file states are unchanged to the digits given.
- **The four-error check of every comparison stays**, and it is the largest-pull test. It localises a failure to its line, it works when a file runs alone, and lowering its power would defeat the purpose of the combined test.

### Stated false-failure probability

With calibrated errors the suite fails falsely with probability at most

P = Σ over comparisons P(|pull| > nσ) + Φ(-3.72) + 2Φ(-3.72).

The sum is Bonferroni's bound over the per-comparison checks and holds whatever their correlation; the last two terms are the one-sided χ² test and the two-sided mean test, 3.0·10⁻⁴ together. A converged comparison at four errors contributes 2Φ(-4) = 6.3·10⁻⁵; this takes its pull as normal. A blocked error that rests on few blocks gives a pull with heavier tails: at the minimum of 32 blocks the tail of Student's t at four errors is 3.7·10⁻⁴, which would raise the bound of the 220 converged comparisons from 1.4 % to at most 8 %. The comparisons of the suite rest on far more blocks and their errors are conservative (mean squared pull 0.60), so the normal value is the one stated, as an assumption. A replica mean contributes the tail of Student's t: 5.6·10⁻⁴ at four errors over 24 replicas, 1.2·10⁻³ over 16, 4.7·10⁻⁵ at five errors over 24. `test_recorded_pulls` logs the bound of the converged comparisons and the combined test, and the count of the others.

In the first CI run of this change (run 47093564655, on main at 5040d2d), the suite made 330 comparisons:

| comparisons | count | bound |
|---|---|---|
| converged, four errors | 220 | 1.39·10⁻² |
| 24 replicas, four errors (G-sector fraction) | 18 | 1.01·10⁻² |
| 16 replicas, four errors | 2 | 2.3·10⁻³ |
| 24 replicas, five errors (head-tail distribution) | 90 | 4.2·10⁻³ |
| combined test | 1 | 3.0·10⁻⁴ |
| **suite** | | **3.1·10⁻²** |

A simulation of the whole suite on synthetic pulls checks the bound, run when the G-sector fraction used 12 replicas (a tail of 2.1·10⁻³ each, 3.75·10⁻² for the 18, and a suite bound of 5.83 %): 92 test sets of two or three normal pulls (220 in all), correlated by ρ within a set, and the 110 replica comparisons as Student variables, 10⁶ suites each. With calibrated errors the suite fails in 5.66 % (ρ = 0) and 5.51 % (ρ = 0.8) of the runs, against the bound 5.83 %; the converged comparisons and the combined test alone fail in 1.42 % against 1.42 %, and the combined test alone in 2.0·10⁻⁴ against 3.0·10⁻⁴. The statement rests on calibrated errors: with every error 12 % too small the suite fails in 18 % of the runs, almost all of it in the per-comparison checks, and the combined test in 1.2·10⁻³, because the mean test takes unit variance; with errors 6 % too large, as for long uncorrelated runs, in 3.3 %.

### Measured on the suite

The 220 converged comparisons fall into K = 92 test sets. Their pulls have mean -0.11 (limit ±0.39) and mean square 0.60 (bound 2.12), so the suite passes. The mean square is low for two reasons, measured on main at 1a79fa4, where CI read 0.55 over 89 pulls.

- **The errors are conservative by about 5 %.** Every file with a recorded pull was run under 22 to 29 other seed sets (the seed of every `System` shifted by a multiple of 1000003, and every comparison recorded, also one beyond four errors), 2193 pulls in all. Their mean square is 0.91; the unshifted seeds reproduce the 89 pulls of CI exactly. The independent pulls rest on 351 to 4·10⁵ effective samples, with a median of 3·10⁴, which is the long-run regime of ADR 0051 where the largest error over the binning levels overstates the plateau: the mean square is 0.97 between 10³ and 10⁴ effective samples, 0.90 up to 3·10⁴ and 0.84 up to 10⁵ (1.08 over the 175 pulls beyond, half of them from three files). For the explicit moves of `free_bosons_periodic`, the file with the most pulls (median 4·10⁴ effective samples), 192 independent chains give a reported error 1.09 times the spread of their means, pull variance 0.86 with the reported error and 1.02 with the spread, while every level with 73 to 4687 blocks lies within 3 % of the spread. Per file the mean squares range from 0.69 to 1.44, within about two standard errors of 0.91, except `trotter_exponent` with 1.80 over 24 pulls, most of it one pull of -4.5.
- **The fixed seeds are a low draw.** The suite statistic over the first 21 shifted seed sets, all 89 test sets each, has mean 0.91 and standard deviation 0.14, its lowest value 0.65. The fixed seeds give 0.55, 2.5 standard deviations below the mean and below all 21; drawing one shifted seed per test set independently gives 0.55 or less with probability 10⁻³. Since the seeds are fixed, the suite reads this one draw on every run until a draw order changes.

Neither is a defect of an error: the reported errors are those of the blocking estimate, and the combined test reads one fixed draw. With calibrated errors the mean square would scatter around 1, with the errors of the suite around 0.91, and the lower end of the χ² interval would fail on draws like the fixed seeds, which is why it is not tested.

Power, from these 92 pulls: the combined test fails when every independent pull is shifted by +0.50 or -0.28 errors, when every second pull is shifted by two errors, and when every error is too small by a factor 1.88 (1.46 for calibrated errors). Of the shifted pulls, one would fail its own four-error check at a shift of two errors, and none at a shift of one. End to end, eight files with energies (`harmonic_trap_one_particle`, `harmonic_pair_bosons`, `harmonic_pair_distinguishable`, `harmonic_trap_two_bosons`, `harmonic_trap_bosons`, `trotter_exponent`, `start_independence`, `thesis_worm_energies`, 62 comparisons, K = 21) were run with `estimate` of both energy observables returning the mean plus two errors: all 73 tests of the files passed, and the combined test failed in both statistics, mean 1.73 against the limit 0.81 and mean square 3.55 against 3.32. With one error added, the mean 0.73 stayed inside 0.81 for these 21 pulls; over the 92 pulls of the whole suite it would be caught.

## Considered and not adopted

- **All statistical comparisons in one file.** It removes the need to collect, but it breaks the layout by subject (scenarios, moves, invariants), makes one file the bottleneck of the parallel run, and every new statistical test would have to be written there.
- **A count-dependent threshold in place of four errors**, the largest pull against the maximum of that many normal deviates, as #73 proposed. The count is known only once every worker has finished, so the threshold could not be applied where the comparison is made: a file run alone would test nothing, and a failure would be reported by the combining step instead of at its line. A fixed threshold for an assumed count is a fixed `nσ` by another name, and at any useful suite-wide level it lies above four, which lowers the power of every single comparison.
- **Every pull in the χ², with the correlations modelled.** The correlation of two observables of one chain depends on the system and the move set, and `estimate` does not report it; a guessed correlation gives a χ² of unknown distribution.
- **Replica means in the χ²**, each pull mapped to a normal score through its own t distribution. The replica count does not reach `agrees` with the `(mean, error)` pair, and a χ² with t-distributed terms at the wrong degrees of freedom is the failure mode the issue warns of.
- **The lower end of the χ² interval.** See the measurement above: it tests a property, conservative errors, that the blocking estimate has by construction.
- **A mean test in units of the pulls' own spread** (Student's t), which would recover the power that conservative errors cost. `unbiased` is the one test of a mean pull that the calibration file already uses; a second variant is not worth its code while the mean test catches a shift of half an error.
- **A results file per test file written at its end.** ParallelTestRunner has no hook after a file, and a file that throws would write nothing. One line per comparison needs no hook.
- **The Wilson-Hilferty χ² quantile.** Accurate enough, but hand-written, while SpecialFunctions is a maintained test dependency already.

## Consequences

- A weak deviation shared by many comparisons fails the suite, and the log lists the independent pulls, largest first, with their file and test set.
- The seeds are fixed, so the suite is deterministic: the combined test changes its verdict only when the draw order changes, references are re-recorded or tests are added. The probability above is that of a false failure at such a change.
- The 18 G-sector comparisons ran over 12 replicas at four errors and gave 3.75 % of a suite bound of 5.8 %. They now run over 24 replicas, which lowers the suite bound to 3.1 % without loosening a threshold, and halves their statistical error.
- A test set that reads two chains contributes one pull; splitting it gives the combined test more power.
- A filtered run (`julia --project=test test/runtests.jl scenarios/`) combines the pulls of the selected files only.
