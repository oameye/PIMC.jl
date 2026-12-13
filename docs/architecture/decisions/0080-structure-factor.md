# 0080: StructureFactor is a diagonal estimator on the momentum sets of GreensFunction

Status: accepted. Uses the `distribution` contract of 0042 and the momentum sets of 0039.

## Context

Bragg spectroscopy and the cold-atom flagships compare with the static structure factor
S(q) = ⟨|ρ_q|²⟩/⟨N⟩ of the periodic box and its connected part S_c(q), which removes the
Bragg peaks ⟨ρ_q⟩ of a lattice (docs/derivations.md §21). The package had the pair distance in
real space only. Several choices were open: the wavevector sets, the normalisation in the
grand-canonical ensemble, how S_c and its error follow from the accumulators, which sector
takes the samples, and whether the intermediate scattering function F(q, τ) belongs here.

## Decision

- **The wavevectors are those of `GreensFunction`.** `StructureFactor(s, momenta = MomentumShells(); nmax = 4)`
  takes `MomentumShells` or `MomentumGrid` and calls the same `momentum_rows` and
  `plane_waves!`, so one canonical implementation enumerates the integer vectors and forms the
  factors e^{2πi m x_a/L}. The only change to the shared code is that `plane_waves!` takes
  any `AbstractMatrix`, as `observed_slice` returns a view. The default `nmax = 4` is a
  moderate range; the bound is `largest_nmax` and the size of the histogram.
- **O(N M) per vector and sample, allocation-free.** One buffer of
  (2nmax + 1) × d × capacity plane waves is owned by the observable. ρ_q is the sum over the
  particles of the product of d table entries.
- **One histogram of 3V + 1 points with per-point denominators** (0042): |ρ_q|²/M over N, then
  Re ρ_q/M and Im ρ_q/M over the sample count, and N over the sample count, for the V vectors.
  S is a ratio of averages, ⟨|ρ_q|²⟩/⟨N⟩, as in docs/derivations.md §12.9, which is the grand-canonical
  normalisation by ⟨N⟩ and equals the per-sample ratio at fixed N. It does not use
  `per_particle_accumulator`, since the histogram of ratios of block sums already is the
  accumulator of a ratio of averages, as for `Density` and `GreensFunction`.
- **S_c by the jackknife.** S_c = S - (⟨Re ρ⟩² + ⟨Im ρ⟩²)/⟨N⟩ is nonlinear in the means. The
  delete-one-block jackknife of `HistogramAccumulator` (used by `RegionDensityMatrix`) gives
  S_c with its error, and the same call gives S and averages the shells, so `distribution`
  reports the bias-corrected value of both. The shell mean is taken over the vectors of the
  shell after the nonlinear step, as the Bragg weight of a vector is its own.
- **Z sector only.** The observable takes closed configurations like the other diagonal
  observables; `measure!` skips it while a worm is open.
- **Interface.** `distribution(S)` returns `(; axis, mean, error, connected, connected_error)`
  with the row layout of `GreensFunction`. There is no `estimate`: like `GreensFunction`, it is a profile with no
  scalar. `sample_count` counts the closed samples. The type is exported, the momentum sets
  already are.
- **Workloads and benchmark.** The observable joins `free_N4_M16`, `worm_free_N4_M8` (on a
  grid) and `takahashi_grand_canonical_pair_N2_M8` (shifted beads, ensemble with varying N),
  and one benchmark case times it on a closed configuration.

## Not adopted

- **A separate Fourier path or a new set of wavevectors.** It would duplicate `momentum_rows`
  and the plane waves.
- **The per-sample ratio |ρ_q|²/N through `per_particle_accumulator`.** It is wrong in the
  grand-canonical ensemble (§12.9) and cannot give S_c, which needs the means of ρ_q.
- **Accumulating |ρ_q|² and ρ_q in a scalar accumulator per vector.** One binning accumulator
  per vector is 160 numbers each and would not give the shell mean of a nonlinear function.
- **F(q, τ) in this change.** It is the same ρ_q per slice with an O(M²) correlation over the
  slices and its own axis in τ; it is deferred to its own issue.
- **The Tonks gas beyond two particles as a reference.** The continuum S(q) of free fermions
  is not the finite-M value of the sampled product of pair propagators; the test uses two hard
  points, where the pair propagator makes the slice distribution exact. The chain needs the
  permutation move of `canonical_moves`, as hard points exchange without crossing.
