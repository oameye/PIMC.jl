# 0042: `distribution` reports a batch-means error per point

Status: accepted. Amends 0016 (the result of `distribution`) and 0031 (G-sector estimators reported means only).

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
- **Batch means with a doubling block length.** The accumulator holds 64 block histograms of numerators and of denominators. A sample adds into the current block only; when all 64 are complete, neighbours are merged and the block length doubles. A run ends with 32 to 63 complete blocks, the coarsest level that the blocked error of a scalar also takes into its maximum. The error of point i is that of the linearised series (aᵢ - Rᵢ bᵢ)/⟨bᵢ⟩ from the spread of its k complete block sums and of the block being filled, weighted by its length, covariance of numerator and denominator included (docs/derivations.md §16). The mean and the error rest on the same samples, so a point reached only in the block being filled reports the error of that stretch, not zero. The hot path is that of a histogram of means plus one integer read per addition; the memory is 64 (or 128 with per-point denominators) times the histogram, and a histogram holds at most 10⁶ points (512 MB, or 1 GB), checked where it is built.
- **No effective sample size per point.** It needs the per-sample variance of every point, which costs a pass over all points per sample. The scalar `estimate` of the same chain states how many independent samples the run holds.
- **A point whose denominator sums to zero** (a bin no bead reached in a local fraction) has mean and error zero. A shared denominator that sums to zero leaves no point defined and throws an `ArgumentError` (no closed sample of a G-sector estimator, no pair below rmax, no winding within ±wmax), as `RatioAccumulator` throws for a zero mean denominator. Fewer than two samples throw, as for `estimate`.

## Considered and not adopted

- **A second reader, `distribution_error(o)`.** The value and its error are one reading of one accumulator (0024); a second call can be forgotten, and values would travel without their errors.
- **A vector of per-point named tuples**, `[(; mean, error), …]`. Every plot and every comparison with a reference vector wants the columns, and the axis would still be separate.
- **`Measurements.jl` values.** A dependency in the result type of the public API for a pair of vectors, and it propagates errors as if points were uncorrelated, which the points of one histogram are not.
- **Full blocking per point** (a `RatioAccumulator` per bin). Cost per sample proportional to the number of points, not the beads binned, and 160 numbers per point; see the context.
- **Mean and error from the complete blocks alone.** Consistent as well, but the mean then drops up to one block, a thirty-second of the run, and no longer equals the scalar estimate it shares samples with: a one-bin local superfluid fraction would differ from the global fraction of the same chain.
- **Error from the complete blocks, mean from every sample.** The first implementation. A point reached only in the block being filled had a nonzero mean with error zero.
- **Fewer stored blocks, such as 32.** The error would rest on 16 to 31 blocks: Student's t with as few as 15 degrees of freedom, variance 1.15 and heavy tails at four errors.
- **Replica spread only.** It is what the tests used, and it needs several chains; the rule asks for an error from one run.
- **Jackknife over the blocks.** It equals the delta method to first order for a ratio and costs a pass over the blocks per point; it would matter for a nonlinear function of several points, which no observable reports.
- **Batch means for the scalar `estimate` as well**, so that one method gives every error. Implemented and measured (branch `distribution-errors-scalar-batch-means`): `BinningAccumulator` and `RatioAccumulator` kept their block sums in a one-point `HistogramAccumulator`, with the naive error as floor and n_eff = σ²/error². On the calibration files the scalar errors came out 2 to 5 % smaller than the largest blocked error over levels, and every pull variance rose, paired on the same chains: AR(1) at ϕ = 0.95 from 1.00 to 1.10 (error over exact 1.008 to 0.975), the AR(1) runs above 200 effective samples from 1.13 to 1.19, the 600 pooled energies from 1.06 to 1.11, and the 14 cases of physics chains by 0.00 to 0.11 each (mean |variance - 1| from 0.147 to 0.162); the combined pull test of the selected files went from 0.53 to 0.60. The shift is systematic, the Student tails of 32 to 63 blocks without the margin of the maximum over levels, so the scalars keep the level-wise blocking. The two methods answer different costs: a scalar can afford 40 levels, a histogram of 10⁴ points cannot.

## Consequences

- Every caller that read `last(distribution(o))` reads `distribution(o).mean`; positional destructuring is unchanged.
- The default grid of `Density` holds at most 10⁴ points, ⌊10^(4/d)⌋ and at most 100 per axis (100 in 1D and 2D, 21 in 3D), so its blocks take about 5 MB; the default in 3D was 100 per axis, which would now take 512 MB. An explicit `nbins` is used as given up to 10⁶ points, and the docstring states the memory, 512 bytes per point; the local fractions state theirs, 1024 bytes per point (`nbins = 100` in 3D takes 1 GB).
- `test/observables/distribution_errors.jl` tests the calibration: one pull per replica, chosen by the replica index, over correlated AR(1) series and over chains with exact finite-M densities, cycle fractions, Green's functions and one-body density matrices; the error of independent samples fails the same test.
- The pulls do not enter the combined pull test of 0036, which takes only estimates that state at least 200 effective samples.
