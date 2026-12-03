# 0024: `estimate` reports the effective sample size

Status: accepted

## Context

`estimate` returned `(; mean, error)`, the error being the largest blocked standard error over the levels with at least 32 blocks (docs/derivations.md §16). A run that is not much longer than its autocorrelation time reaches no plateau and reports too small an error: at five statistical inefficiencies per run the error is about a third of the true one and the pulls have a variance near 9 (issue #71). Nothing in the result said so. A chain whose exchange fraction never changed reported 0.000 ± 0.000, which reads as a perfect measurement.

Measured over AR(1) series with a known variance of the mean, the number of independent samples the reported error stands for, n_eff = σ²/error² with σ² the sample variance, separates the two regimes. An unconverged run cannot report n_eff much above 32 to 64, because its largest level holds that many blocks; a converged run reports n/s with s the statistical inefficiency. The pulls have a variance far above one below n_eff ≈ 40 and are calibrated above n_eff ≈ 200.

## Decision

- `estimate` returns `(; mean, error, effective_samples)`. `effective_samples` is n_eff = σ²/error², a `Float64` between 0 and the sample count. The name is the "effective sample size" of the Monte Carlo literature (Sokal, *Monte Carlo methods in statistical mechanics*, 1997: n/2τ_int; Geyer, Stat. Sci. 7, 473 (1992)).
- The docstring states the measured regimes: unreliable below about 40, calibrated above about 200.
- A series without fluctuations reports error 0 and `effective_samples` 0. The accumulator sums the deviations of the block means from the first sample, so a constant series has variance 0 exactly at every level instead of a rounding remainder, and its zero is distinguishable from a measured error. The mean is still the plain sum of the samples over their count.
- A ratio of two averages (`RatioAccumulator`, read by `RotationalSuperfluidFraction`) returns the same three fields. Its error is that of the linearised series (a - R b)/⟨b⟩, so its `effective_samples` is σ²/error² of that same series: the error and the effective sample size are one reading of one series, as for a single average, and the regimes above apply unchanged. With a constant denominator the linearised series is a/b, and the three fields are exactly those of a over b. Both accumulators compute the error and n_eff through one helper from the block variances of their series, so the two cannot drift apart. `RatioAccumulator` is declared `public` next to `BinningAccumulator`, as a building block for user observables that are ratios and so that it is tested through the public interface.
- The `Efficiency` benchmark stops a chain only when the energy error is below the target and rests on at least 200 effective samples.

Considered and not adopted:

- A separate function, `effective_samples(o)`. The error and how far it can be trusted are one reading of one accumulator; a second call can be forgotten, and the error would travel without its qualifier.
- Throwing, or reporting no error, below a floor of effective samples. The transition from unreliable to calibrated is gradual between 40 and 200, so any floor is a chosen number that would turn a statistical judgment into control flow. Short runs are legitimate (pilot runs, tests, the chunks of a stopping rule, #58), and a caller that needs a floor states it by comparing the field.
- An explicit reliability state, such as an enum `Converged`/`Unconverged`. It hides a continuous quantity behind a threshold fixed in the package.
- The integrated autocorrelation time in place of n_eff. It is equivalent, τ_int = n/(2 n_eff) in samples, but a minimum is stated in independent samples, and n_eff needs no sample spacing to read.
- `NaN` for the constant series. It is not data that a comparison can use (`NaN >= 200` and `NaN < 200` are both false), while 0 fails every minimum.
- For the ratio, the smaller of the effective sample sizes of the numerator and the denominator. Neither series carries the error of the ratio: their correlation enters the delta method, and a numerator and denominator that fluctuate together give a ratio far better determined than either.
- The plateau value in place of the maximum over levels, which would remove the 6 % overestimate for long uncorrelated runs (#71). It changes the error itself and is independent of this decision.

## Consequences

- The result has a third field. Destructuring into two names still reads the mean and the error.
- A minimum number of samples, as for the stopping rule of #58, is stated in effective samples.
- The blocked variances change in the last bits from the shifted sums; means are bit-identical, so the recorded golden energies are unchanged.
- `test/observables/calibration.jl` tests the signal: long AR(1) runs and the physical chains report a few hundred effective samples and calibrated pulls; short runs report fewer than 64 and pulls that are too wide; sorted by their effective sample size, AR(1) runs above 200 are calibrated and runs below 40 are not.
- n_eff does not detect a chain trapped in one part of configuration space that still fluctuates there, such as permutations frozen by a collapsed sector weight (#70): no single-chain estimate can. Independent replicas (#38) are the remedy there.
