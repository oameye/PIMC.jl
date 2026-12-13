# 0070: No cache of the pair-gradient coefficients

Status: rejected; the pair-gradient cache that 0066 and 0068 left open stays not adopted

## Context

ADR 0068 caches the total force on each bead. Moving bead p updates the force on every other
present bead q by the pair gradient at the old separation, taken away, and at the new one,
added, so a proposal evaluates two coefficients `pair_gradient(U, rr)` = U′(r)/r per
neighbour. The old one depends only on the stored positions and could be cached.

## Decision

The coefficients are not cached. Each proposal evaluates the old and the new coefficient, as in
0068.

## Measured

The cache was implemented (scalar coefficients, capacity × capacity × M, staged rows committed
on acceptance, rows and columns exchanged with the force columns) and measured against 0068 on
one thread, Takahashi-Imada, `canonical_moves`, trap in 2D, 100k steps, best of three:

- With `HarmonicInteraction`, whose coefficient is a constant, the cache saves nothing and the
  step is 10 to 25 % slower at N = 8, M = 32; N = 32, M = 16; and N = 8, M = 256.
- With a Gaussian pair potential (one `exp` per coefficient) the step time does not change
  within the noise.

The ceiling explains the result. In a profile of 0068 with the Gaussian at N = 32, M = 16,
`pair_gradient` takes 22 % of the time. The cache removes the old coefficient only, half of
that, about 11 %, and the strided writes into two capacity × capacity × M arrays, the reset of
the staging mask and the row copies on commit cost as much.

## Not adopted

- **The cache, with its overhead reduced.** The gain stays bounded by half the share of
  `pair_gradient`, only for an expensive pair potential, for O(N²M) memory and a second staging
  layer that every mutator of labels and presence must keep consistent.
- **A vector cache (dim × N × N × M)** of 0066: it stores the same information as the scalar
  coefficient times the minimum-image separation.

## Consequences

- The force cache of 0068 is unchanged.
- The larger repeated work under an expensive pair potential is elsewhere: the potential at a
  moved bead's new separation is evaluated by the pair action of both links it ends and again by
  `pair_gradient`. A joint evaluation is not adopted (#217): only `HarmonicInteraction` has
  `pair_gradient`, and it has no transcendental call to save.
