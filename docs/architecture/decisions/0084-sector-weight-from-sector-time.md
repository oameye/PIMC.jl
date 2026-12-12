# 0084: The sector weight is estimated from the time in each sector

Status: accepted. Replaces the walk on a grid and the median of its levels of 0020.

## Context

`OpenClose` tuned its sector weight w by a walk of one notch of a factor 1.25 per window of
100 attempts, down when more than half of the attempts found a worm open, and `thermalise!`
left the median of the levels. A weight counted as settled when the middle half of all levels
spanned at most 21 notches. In bulk ⁴He with N = 64, grand canonical, a stay in G lasts many
windows, the walk makes excursions of tens of notches, and the spread of the recorded levels
never falls below 21 notches however long the thermalisation: three jobs of 12 hours did not
reach `measure!` (issue 235). The criterion measured the window length against the stay time,
not the convergence of w.

## Decision

- **The weight is the estimate of 1/r.** At fixed w, P(G)/P(Z) = w r, so E[1_G/w]/E[1_Z] = r
  for every w. The tuning counts a Z attempt as 1 and a G attempt as 1/w with the w that acted,
  sums over all attempts, and sets w = 1/r̂ after every window. The target fraction G_TARGET
  is unchanged. A stay of many windows enters as its share of the attempts. The argument for
  convergence, a martingale-difference sum with a change of the weights of order 1/K per
  window, is in docs/derivations.md §12.4.
- **The uncertainty is the regenerative one.** The sums over the cycles (one stay in each
  sector) give var(ln r̂) as the variance of a ratio of sums. The weight is settled when at
  least 30 cycles are complete and the uncertainty of ln r̂ is at most 0.3. Over 40 seeds the
  estimate agrees with the spread of ln r̂ (0.19 against 0.23, 0.096 against 0.10).
- **Two safeguards.** The estimate counts at least a quarter of the attempts in each sector,
  so one stay cannot send w down by the number of attempts per window (10⁻¹⁹ within 50 windows
  without it, in 24 trapped bosons); and the sums hold the last two epochs of doubling length,
  so a transient of the first windows is forgotten. Neither changes the limit.
- **`settle!` leaves the weight of the completed cycles.** The tuning keeps the weight of its
  last window for `resume!`, so a thermalisation in pieces is still the same chain as one call.
- **The public surface is unchanged**: `sector_weight`, the keyword of `OpenClose`, and the
  refusal of `measure!`, whose message now names the missing cycles.

## Not adopted

- **A Robbins-Monro update of ln w with a decreasing gain.** The step is bounded, so a first
  weight far from the tuned one needs a constant gain until the iterate crosses the target, and
  a stay of L windows then moves ln w by L times the gain. The excursion falls only with the
  number of crossings, which grows with the stay time as the cost of the pooled estimate does,
  times L. The pooled estimate uses the same stays with their natural weight.
- **Windows whose length follows the stay time.** It needs a stay time before the first stay
  has ended, and keeps the walk and its correlated excursions.
- **Pooling without a floor or without forgetting.** Measured: the weight of 24 trapped bosons
  fell to 10⁻¹⁹ in the first stay and stayed there, because a later G attempt at that weight
  counts 10¹⁹ against all other terms; each safeguard alone is needed (docs/derivations.md
  §12.4).
- **Bounded weights (the binomial score of the windows).** They need all windows kept, or
  a histogram of weights, and do not move a weight fast from far away.
