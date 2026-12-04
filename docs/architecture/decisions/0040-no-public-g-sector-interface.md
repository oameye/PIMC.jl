# 0040: No public interface for user G-sector observables

Status: accepted. Follows 0031 and 0039.

## Context

0031 deferred three extensions of the G-sector estimators (#105). 0039 adopts G(k, t) at the
momenta of the torus, and the end regrowth of n(r) is adopted with its own record. This record
decides the third: a public interface through which a user writes an observable that samples
open worms as the built-in ones do.

## Decision: the G-sector observable interface stays internal

A user observable implements `observe!(o, s)` (public) and sees the closed configurations only.
To sample open worms as `GreensFunction`, `OneBodyDensityMatrix` and `CondensateFraction` do,
it needs four internal names: `observes(o, sector)` to receive G samples, `worm_move(moves)` to
find the `OpenClose` that defines the G sector, `worm_sample_weight(worm, s)` = 1/(C M) to
normalise a G sample against the Z sector, and `check_observable(o, s, moves)` with
`check_worm` so that `measure!` refuses an estimator paired with another `OpenClose` or a worm
of another largest gap.

**Deletion test.** The interface would remove complexity from no caller: no user observable
of the G sector exists, and the built-in estimators would read the same four functions they
read now. It would add four public contracts that are still moving: C gained the
particle-number dependence of the grand-canonical ensemble (0030) right after the estimators
were merged, and the largest-gap check came with 0031. A user observable would also have to repeat the
bookkeeping that makes the ratio unbiased (count closed samples, weight open ones by
1/(C M), choose b = 1 or b = N), which is the part that is easy to get wrong and that the
tests of the built-in estimators check against exact values.

**Coverage without it.** After 0039 the built-in estimators give G(k, gτ) at every gap and
momentum shell, n(r) and the condensate fraction, the quantities the thesis and the worm
literature read from the G sector. Every further quantity that is a function f(h - t, g) of
the worm alone is a new built-in estimator with an exact finite-M test, written in the file
that holds the other three.

Considered and not adopted:

- **Make the four functions `public`.** No layer, but four contracts for no current user,
  and a user estimator would carry no exact test of its normalisation.
- **An abstract `GSectorObservable` with a hook `observe_open!(o, s, weight)`**, the package
  counting closed samples and passing 1/(C M). The denominator differs between estimators (1
  per closed sample for G, N for n(r) and n₀/N), so the hook would need a second method for it:
  a layer over the four functions with more surface than they have.
- **A generic estimator `WormEstimator(f, s, moves)`** for a user function f(h - t, g). It
  needs a function-typed parameter, it would duplicate the accumulators of the built-in
  estimators, and f with its normalisation is exactly what the built-in ones pin down.

Revisit when a user needs a G-sector quantity that is not f(h - t, g) of the worm, such as an
estimator that reads the other worldlines while the worm is open.
