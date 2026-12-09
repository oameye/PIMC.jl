# 0069. Smooth the squared pair-table angle cutoff

**Status:** Accepted

## Context

The squared pair table sums partial waves through the angle cutoff at `t = 20`. Above it,
the table linearly continues the last two angular entries with a slope capped at one. Since
`t = rr′η²/σ` and `σ = 2λτ`, changing `τ` can move a table node across the cutoff. The previous
branch changed the node from the partial-wave sum to the continuation without matching their
values or derivatives.

For the default helium table at `r = r′ = 3.0303 Å`, the crossing node had an action jump of
0.117. Its relative link weight changes by 1.65·10⁻¹¹ of the shortest link between those
radii, because the free factor is `exp(-20)`.

## Decision

Blend the partial-wave sum into the existing continuation over `18 < t < 20` with a quintic
smoothstep. Include the derivative of the blend weight in the stored `τ`-derivative. Beyond
the cutoff, continue from the two immediately preceding angle entries so the continuation
anchor does not change discretely when `τ` moves.

## Alternatives

- Removing the cutoff evaluates the cancelling partial-wave sum at larger `t`, where rounding
  grows as `exp(t)` and the result is not resolved.
- Moving the cutoff changes where the discontinuity occurs but does not remove it.

The smooth transition keeps the current cutoff and its free-link weight bound while making
the table action and its `τ`-derivative continuous at the cutoff. It does not improve the
partial-wave sum's absolute accuracy near `t = 20`.

## Validation

For the default helium grid, the table derivative at a node crossing is -51.969, against
-51.914 from a centered difference with step `10⁻³τ`. The absolute difference is 0.056,
compared with the discontinuous pre-change result. The pair weight at the affected link is
about 1.5·10⁻¹⁰ of the shortest link between the same radii.
