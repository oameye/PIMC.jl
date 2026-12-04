# 0045: Estimators per particle take a ratio of averages in the grand-canonical ensemble, selected by the ensemble type

Status: accepted. Replaces the refusal of `PairDistance`, `PermutationCycles` and `WindingSuperfluidFraction` in the grand-canonical ensemble that 0030 decided.

## Context

`PairDistance`, `PermutationCycles` and `WindingSuperfluidFraction` divide each sample by a function of N: the pairs M N(N - 1)/2, the particles N, and 2dλβN. In the grand-canonical ensemble the physical quantity is a ratio of ensemble averages, ⟨a⟩/⟨b⟩ (docs/derivations.md §12.9), as for `CondensateFraction`, `OneBodyDensityMatrix` and `Compressibility`, which accumulate the pair (a, b) in a `RatioAccumulator`. In the canonical ensemble b is a constant and ⟨a⟩/⟨b⟩ = ⟨a/b⟩, but the ratio of two sums rounds differently from the sum of ratios, so a `RatioAccumulator` in the canonical ensemble would change every canonical estimate in its last digits. The canonical estimators and their reference results must stay bit-identical.

## Decision

- **Every sample is the pair (a, b)**, pushed by `push_ratio!`. The accumulator is chosen from the ensemble type when the observable is built (`per_particle_accumulator`): a `BinningAccumulator` of a/b in `Canonical`, a `RatioAccumulator` of a and b in `GrandCanonical`. The accumulator is a type parameter of the observable, so the choice is resolved at compile time and the loop stays static.
- **One meaning, one path.** a and b are formed in one place per observable for both ensembles. The canonical sample a/b is the same floating-point expression as before, so canonical estimates, distributions and errors are unchanged bit for bit (checked on the canonical shared workloads against main).
- **An observable fits one ensemble.** `check_observable` refuses a system of the other ensemble, as it refuses a system of another size.
- **Buffers are sized for the capacity** (the cycle counts, the per-link buffers of the local winding profile), and every loop runs over the present particles 1..N only.
- `distribution` of the three observables already divides a sum over the samples by a sum over the samples, which is the ratio of averages in both ensembles; it is unchanged apart from the lengths 1..capacity of `PermutationCycles` and its value for runs without any particle (zeros, not NaN).

## Not adopted

- **A `RatioAccumulator` in both ensembles.** One accumulator type, but every canonical estimate changes by rounding, and with it every canonical reference comparison; the delta-method error of a constant denominator is the error of a/b, so nothing is gained.
- **The average of per-sample ratios in the grand-canonical ensemble.** It estimates Σ_N P(N) a_N/b_N, which is no property of the ensemble, and is undefined for N = 0 (and N < 2 for pairs). The tests show it differs from the exact ratio by 6 to 34 errors.
- **A run-time branch on `fixed_particle_number`** inside `observe!` with both accumulators as fields. It carries an unused accumulator per observable and a branch in the loop, where the type parameter states the choice once.
- **Keeping the refusal.** The three estimators have the definition above and are the ones a user of the grand-canonical ensemble needs first (exchange, superfluid fraction, pair correlations).

## Consequences

- The three observables carry the accumulator type as a parameter: `PairDistance{A}`, `PermutationCycles{A}`, `WindingSuperfluidFraction{P, A}`. Their constructors, keywords, `estimate` and `distribution` are unchanged.
- `PairDistance` needs a capacity of at least two in place of N ≥ 2; in the canonical ensemble the two are the same.
- An estimate over a run whose denominator has mean zero (no pair, no particle) throws an `ArgumentError`, as `RatioAccumulator` does.
