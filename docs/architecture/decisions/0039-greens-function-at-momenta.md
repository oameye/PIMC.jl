# 0039: GreensFunction samples the plane waves of the torus up to a shell |n| ≤ nmax

Status: accepted. Extends 0031 and the `distribution` contract of 0042. 0049 averages the
k ≠ 0 values over regrown worm ends: with it the k = 0 row of `nmax > 0` equals the
`nmax = 0` value up to 10⁻¹² relative (to the bit with `regrowths = 0`), and the cost per
sample is that of 0049.

## Context

`GreensFunction` estimated G(t) = ⟨a₀†(t) a₀(0)⟩ of the uniform mode only (0031). The
momentum distribution n_k = G(k, t → 0) is the quantity a time-of-flight experiment measures,
and the decay of G(k, t) in t at fixed k carries the single-particle excitation energies.
Both need G at the non-zero momenta k = 2πn/L of the torus. The estimator is
cos(k·(h - t))/(C M L^d) at the gap of the sample (docs/derivations.md §12.7).

Neither histogram of 0031 holds the data: the k = 0 profile keeps only the gap, and the n(r)
histogram only the binned radial head-tail distance at the gap of one link. G(k, t) needs the
head-tail displacement of every open sample, and the k = 0 profile is its first row.

## Decision

- **One observable.** `GreensFunction(s, moves; nmax = 0)` accumulates G(k, gτ) for every
  integer vector n with |n| ≤ `nmax`, averaged over the shells of equal |n|, at every gap.
  The default is the uniform mode alone, with the arithmetic of 0031, so its results are
  unchanged to the bit.
- **Shells, not vectors.** One value per shell |n|², like the radial bins of
  `OneBodyDensityMatrix` and `PairDistance`. A shell holds -n with n, so its mean of
  e^{-ik·Δ} is real and the estimator sums cosines.
- **An integer cut-off.** `nmax` bounds |n|, so the set of momenta is exact. A physical cut-off
  `kmax` would put shells on the boundary at the mercy of rounding of kmax L/2π.
- **One `HistogramAccumulator` of shells × m̄ points** (0042), shell index fastest, over the
  shared denominator of the closed samples. Every value has the batch-means error of 0042, at
  no other cost than the additions of the histogram.
- **`distribution(G)` returns `(; axis = (k, t), mean, error)`**, the contract of 0042 with two
  axes: the shell momenta and the times, and `mean` and `error` as shells × m̄ matrices, so
  that `mean[i, g]` is G(k_i, gτ). The matrix shape is a reshape of the accumulator's vector,
  not a copy. `Density` returns its d-dimensional grid as a flat vector, but its axes are one
  coordinate repeated d times; here the two axes differ and the matrix carries them.
- **A bounded cut-off.** `nmax` lies in 0..`largest_nmax(d)`, the largest value whose cube
  |n_a| ≤ nmax holds at most 10⁴ integer vectors (4999, 49 and 10 in one, two and three
  dimensions). The shells are enumerated from the cube and a sample sums over the vectors of
  the ball, so both stay bounded; the limit is the same 10⁴ as the default grid of `Density`
  (0042). The cut-off is converted to `Int` once at the boundary, so a cut-off of any integer
  type sizes every buffer alike.
- **Cost per sample**: d(2 nmax + 1) complex exponentials and one product over the axes per
  vector of the ball |n| ≤ nmax, in a buffer of the observable. It runs only for the samples
  of an open worm, and is allocation-free.

## Not adopted

- **A separate `MomentumDistribution` observable** at the gap of one link. It would be the
  first column of the same matrix and a second implementation of the same estimator.
- **Every vector n separately.** For a lattice or a rotation-breaking potential the
  directions differ; the shell mean is still a well-defined quantity there, and a resolved
  set of vectors can be added as a keyword if a use needs it. It would multiply the output by
  the multiplicity of each shell and give an output whose index the user must decode.
- **G(k) from the n(r) histogram by a Fourier-Bessel transform.** It would hold only the gap
  of one link and carry the binning error of the histogram.
- **A flat vector from `distribution`**, as `Density` returns. The caller would decode the
  shell-major index against two axes of different meaning.
- **A cut-off bounded only by memory.** The enumeration of (2nmax + 1)^d vectors is the cost
  that grows first, and with no bound an `nmax` of a few hundred in three dimensions runs out
  of time before the histogram runs out of memory.
- **Sine moments.** For a real Hamiltonian G(x, y; t) = G(y, x; t), and the sine part vanishes;
  the shell sum cancels it exactly per sample.
