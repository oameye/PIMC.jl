# 0081: The Luttinger parameter is a function of two observables

Status: accepted

## Context

The Luttinger parameter K of a one-dimensional gas on a ring follows from the zero modes of the particle number N and of the winding number W, which are discrete Gaussians at low temperature (docs/derivations.md §22). The package already samples both: `distribution` of `ParticleNumber` and of `WindingNumber` return the histograms with blocked errors. The moment form π√(⟨W²⟩⟨δN²⟩) fails when either distribution is narrow, so K is read from the fit of the two Gaussians. The question is where this lives.

## Decision

`luttinger_parameter(n::ParticleNumber, w::WindingNumber) -> (; mean, error)`, exported, a reader of two observables that exist already. The function fits a, ν and b by maximum likelihood on the histograms, each normalised over the range of its histogram, and returns K = π/(2√(ab)) with the delete-one-block jackknife error over the blocks of the two histograms deleted together. `jackknife` takes several `HistogramAccumulator`s for this, with one code path for one and for several. Neither observable changes.

The function takes no length, temperature or velocity: K does not depend on them, and the fit needs only the integers of the histograms. It throws an `ArgumentError` where the input enters when the system is not one-dimensional, when the histograms were not filled by the same samples, and when N lies on fewer than three values, as in the canonical ensemble, where N is a constant, or W on a single value: the maximum of the likelihood then lies at a = ∞. A grand-canonical run on three or more values is fitted, however narrow.

## Not adopted

- **A new observable `LuttingerParameter(s)`.** It would accumulate the same two histograms a second time, so that a user who wants N, W and K runs three observables over the same data, and the jackknife could not use the blocks of the ones the user already measures. It would also make N and W a pair of types that must be built together.
- **A function of the estimates of ⟨N⟩, ⟨δN²⟩ and ⟨W²⟩ (moment inversion).** Matching the moments of the discrete Gaussians gives the same point as the maximum likelihood, because they are exponential families, but it throws away the error of the histograms and the truncation of the range; for the Tonks gas of the scenario test (β = 1.7, L = 3, μ = 4.5) the plain moment form is 0.84 against K = 1 for the exact distributions. The issue quotes 0.26 for the Tonks gas of the reference implementation, at parameters not reproduced here. The fit on the histograms is the better contract.
- **Errors by propagating the point errors of the histograms.** The points of one histogram are correlated, and so are N and W within a chain; no model of that is needed with the jackknife over blocks, as for `RegionDensityMatrix`.
- **A velocity and the fit parameters in the return value.** v follows from a, K and L, but no consumer needs it; a result with `mean` and `error` is the shape of `estimate`, `coherence` and `natural_orbital`. They can be added when one does.

## Consequences

- The systematic error of the zero-mode form is not in `error`. For hard points (K = 1) at N ≈ 3, β = 1.7, L = 3 the fit of the exact distributions gives 0.987; the scenario test states it and takes it as the reference (test/scenarios/luttinger_tonks.jl).
- Both observables must run in the same `measure!` call, or at least see the same number of samples, and only the Z-sector samples of the worm algorithm enter both, so the counts agree.
- The Lieb-Liniger comparison with the Bethe-ansatz K(γ) at low temperature is deferred (issue linked in the pull request).
