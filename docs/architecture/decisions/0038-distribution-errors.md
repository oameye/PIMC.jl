# 0038: `distribution` reports a batch-means error per point

Status: accepted, the shape of the result open for discussion. Amends 0016 (the result of `distribution`) and 0031 (G-sector estimators reported means only).

## Context

`distribution(o)` returned `(axis, values)`, means without errors, for nine observables: `Density`, `PairDistance`, `PermutationCycles`, `WindingNumber`, the local profiles of `WindingSuperfluidFraction` and `RotationalSuperfluidFraction`, `ParticleNumber`, `GreensFunction` and `OneBodyDensityMatrix`. None carried an error, against the rule that error bars account for autocorrelation. Every point of all nine is a ratio of two averages, ⟨aᵢ⟩/⟨bᵢ⟩:

| observable | numerator of point i | denominator |
|---|---|---|
| `Density` | beads in bin i, over M Δ^d | 1 per sample, shared |
| `ParticleNumber` | [N = i] | 1 per sample, shared |
| `PairDistance` | pairs in bin i, over Δ | pairs below rmax per sample, shared |
| `PermutationCycles` | particles in cycles of length i | N per sample, shared |
| `WindingNumber` | weight of winding i | weight within ±wmax per sample, shared |
| `GreensFunction` | 1/(C M L^d) of open samples with gap i | 1 per closed sample, shared |
| `OneBodyDensityMatrix` | 1/(C M shell) of open samples of gap 1 in bin i | N per closed sample, shared |
| `WindingSuperfluidFraction` profile | superfluid weight in bin i | beads per slice in bin i, per point |
| `RotationalSuperfluidFraction` profile | local numerator in bin i | local denominator in bin i, per point |

The scalar estimators already take the ratio error by the delta method under blocking (`RatioAccumulator`, 0024). Blocking every point the same way would hold 40 levels of four numbers per point, and each sample would push a value into every point, also into the points it did not reach: for the 64² density of a 2D trap that is 4096 pushes per sample against the 24 beads it bins, and 5 MiB of state.

## Decision

- **`distribution(o) -> (; axis, mean, error)`.** The named fields follow `estimate(o) -> (; mean, error, effective_samples)`: `mean` is the value and `error` its standard error, here vectors along `axis`. Positional destructuring into two names still reads the axis and the values, so `x, n = distribution(d)` keeps its meaning.
- **One accumulator for all nine, `HistogramAccumulator(npoints; denominators = 1)`**, `public` with its three writers `add_numerator!`, `add_denominator!` and `end_sample!`, next to `BinningAccumulator` and `RatioAccumulator`, as a building block for user observables that are histograms. `denominators` is 1 (shared) or `npoints` (one per point); the table above shows that both occur. Its reader is `estimate(acc) -> (; mean, error)`.
- **Batch means with a doubling block length.** The accumulator holds 64 block histograms of numerators and of denominators. A sample adds into the current block only; when all 64 are complete, neighbours are merged and the block length doubles. A run ends with 32 to 63 complete blocks, the coarsest level that the blocked error of a scalar also takes into its maximum. The error of point i is the naive error of the k block means of the linearised series (aᵢ - Rᵢ bᵢ)/⟨bᵢ⟩, covariance of numerator and denominator included (docs/derivations.md §16). The hot path is that of a histogram of means plus one integer read per addition; the memory is 64 (or 128 with per-point denominators) times the histogram.
- **No effective sample size per point.** It needs the per-sample variance of every point, which costs a pass over all points per sample. The scalar `estimate` of the same chain states how many independent samples the run holds.
- **A point whose denominator sums to zero** (a bin no bead reached in a local fraction) has mean and error zero. A shared denominator that sums to zero leaves no point defined and throws an `ArgumentError` (no closed sample of a G-sector estimator, no pair below rmax, no winding within ±wmax), as `RatioAccumulator` throws for a zero mean denominator. Fewer than two samples throw, as for `estimate`.

## Considered and not adopted

- **A second reader, `distribution_error(o)`.** The value and its error are one reading of one accumulator (0024); a second call can be forgotten, and values would travel without their errors.
- **A vector of per-point named tuples**, `[(; mean, error), …]`. Every plot and every comparison with a reference vector wants the columns, and the axis would still be separate.
- **`Measurements.jl` values.** A dependency in the result type of the public API for a pair of vectors, and it propagates errors as if points were uncorrelated, which the points of one histogram are not.
- **Full blocking per point** (a `RatioAccumulator` per bin). Cost per sample proportional to the number of points, not the beads binned, and 160 numbers per point; see the context.
- **Fewer stored blocks, such as 32.** The error would rest on 16 to 31 blocks: Student's t with as few as 15 degrees of freedom, variance 1.15 and heavy tails at four errors.
- **Replica spread only.** It is what the tests used, and it needs several chains; the rule asks for an error from one run.
- **Jackknife over the blocks.** It equals the delta method to first order for a ratio and costs a pass over the blocks per point; it would matter for a nonlinear function of several points, which no observable reports.
- **Batch means for the scalar `estimate` as well.** It would unify the two, but change every scalar error, the effective sample size and the calibration recorded in 0024 and 0036; it is independent of this decision.

## Consequences

- Every caller that read `last(distribution(o))` reads `distribution(o).mean`; positional destructuring is unchanged.
- `Density(s; nbins = 100)` in three dimensions would hold 64 × 10⁶ numbers (512 MiB); the docstring states the memory. `nbins = 32` in 3D is 16 MiB, `nbins = 64` in 2D 2 MiB.
- `test/observables/distribution_errors.jl` tests the calibration: one pull per replica, chosen by the replica index, over correlated AR(1) series and over chains with exact finite-M densities, cycle fractions, Green's functions and one-body density matrices; the error of independent samples fails the same test.
- The pulls do not enter the combined pull test of 0036, which takes only estimates that state at least 200 effective samples.
