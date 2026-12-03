# 0031: G-sector estimators observe both sectors and divide by the C of their own OpenClose

Status: accepted. Builds on 0020 and 0027; the errors of `distribution` are in 0038.

## Context

The Green's function, the one-body density matrix and the condensate fraction are read from
the open worm (#18). Their normalisation is the ratio of the G and the Z sectors divided by
the constant C = w (4πλm̄τ)^{-d/2}/(N M m̄) of the extended weight (docs/derivations.md
§12.7). Three things were missing:

1. `measure!` observed the Z sector only and skipped every scheduled sample in G.
2. An observable sees the system, and C is not on the system. The sector weight w belongs
   to `OpenClose` (0020), changes during thermalisation and is frozen during `measure!`.
3. The estimators need the largest gap m̄, which sets the range of the gaps. A worm records
   it when it opens, and only the `OpenClose` knows it before.

## Decision

- **`observes(o, sector)` (internal)** says whether an observable takes the samples of a
  sector. It is `sector == Sector.Z` by default, so every existing and user observable keeps
  its behaviour, and it is true in both sectors for the three G-sector estimators.
  `measure!` asks it at each scheduled step. The call is resolved at compile time per
  observable type, so the Z-sector path is unchanged and allocation-free.
- **The estimators are built with the moves**: `GreensFunction(s, moves)`,
  `OneBodyDensityMatrix(s, moves; nbins, rmax)`, `CondensateFraction(s, moves)`. They keep a
  reference to the `OpenClose` of the tuple and read its weight and m̄ when they take a G
  sample. `OpenClose` stays the single source of w and m̄, and `observe!(o, s)` keeps its
  two arguments, so the estimators can be observed directly like every other observable.
- **`measure!` checks the pairing at its boundary** (`check_observable(o, s, moves)`): the
  estimator's `OpenClose` must be the one among the moves (`===`), and an open worm must have
  its largest gap. Otherwise the estimator would divide by the C of an ensemble other than
  the one sampled.
- **Each sample is one entry of a ratio of two averages**: a closed sample adds one to the
  denominator, an open one adds f/(C M) to the numerator. C changes between `measure!`
  calls when thermalisation continues in between, and the pooled ratio remains consistent,
  because each sample estimates P(Z) G in its numerator and P(Z) in its denominator.
- **The condensate fraction is the occupation of the zero-momentum mode**, G(τ)/N, at the
  smallest gap. On a finite torus that is the integral of n(r) over the box, and in the
  thermodynamic limit it is the long-range limit of n(r) that #18 names. It is refused for a
  confining potential.
- **n(r) is read at the gap of one link**, the shortest time the worm samples, from the
  minimum-image head-tail distance, with r_max ≤ L/2 so that every shell lies in the cell.
- `GreensFunction` and `OneBodyDensityMatrix` report means through `distribution`, like
  `Density`; `CondensateFraction` reports the fraction with its blocked error through
  `estimate`.

## Not adopted

- **Passing C to a second hook, `observe_worm!(o, s, C)`**, computed by `measure!` from the
  moves. The estimators would need a sentinel C or m̄ when the moves hold no `OpenClose`,
  and an observable called directly outside `measure!` would have no C. It also adds a
  second sample function to the observable interface for three types.
- **Recording w on the worm when it opens**, like m̄ (0020). A worm opened during
  thermalisation keeps a weight that the frozen measurement no longer uses, so the estimator
  would divide by the wrong C. It would also be a second copy of w.
- **A gap or a C field set by `measure!` on the estimator.** It would be state that the
  driver writes into an observable, and it is unset before the first measurement.
- **Normalising without C**, through a sum rule. With gaps of at least one link the samples
  never reach t = 0, where ∫ n(x, x) = N would fix the scale, and P(g | G) alone does not
  fix it (#18).
- **The condensate fraction as the plateau of n(r) beyond a cutoff.** It needs a cutoff
  parameter, and in a finite box n(r) has no plateau, so it is not a finite-system quantity
  with an exact reference.
- **n(r) by regrowing the end of the worm at a set of displaced positions**, as
  `OneBodyDensityMatrixEstimator` in DelMaestroGroup/pimc does. It fills every bin from one
  configuration, at the cost of a staging draw per sample and per displacement. The
  histogram of the stored head-tail distance needs no draws, does not change the random-draw
  order and is exact against the references. The regrowth can be added as a variance
  reduction behind the same normalisation if the histogram is too noisy in practice.
- **Fourier moments of the head-tail displacement in place of the histogram.** They avoid a
  choice of image, which r_max ≤ L/2 already avoids, and they are not the radial function
  that users plot.
- **A public extension interface for G-sector observables.** A user observable would need C
  and `observes`, and no use asks for it yet. `observes` stays internal until one does.
