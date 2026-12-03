# 0020: The G sector of the worm: a largest gap, moves at both ends and in G, a median sector weight

Status: accepted. Amends 0014, which left G-sector mixing open.

## Context

With `worm_moves` a chain could stay in the G sector for tens of thousands of steps, and the
tuned sector weight differed between seeds by up to twenty orders of magnitude. A chain that
left thermalisation with a collapsed weight did not open a worm again, so permutations were
not sampled in the measurement that followed: on four trapped bosons with a harmonic pair
interaction (β = 4, M = 8 to 32) the exchange fraction of such runs was 0.70 ± 0.05 against
0.75, and its cost in steps was three orders of magnitude above that of the healthy runs.
The statistical-efficiency benchmark left out every worm workload for this reason, and the
golden gate could find a run without an energy sample (#51).

Measured causes (docs/derivations.md §12.4):

1. The gap could grow to M - 1. In a confining potential a worm of two beads is held by
   e^{-2τV} only and spreads far beyond the thermal cloud, where closing regrows a whole
   worldline and is refused. The mean stay in G grew from 8 steps to 10³ with the distance
   of the tail from the trap centre.
2. The tail did not move, and in G nothing but the head did: `Displace` and `Reshape` were
   skipped. A worm whose ends sat on worldlines that were far apart, as happens before the
   configuration has thermalised, stayed open until the weight had fallen far enough to
   accept a stretched bridge.
3. The weight was multiplied by 0.8 or 1.25 after every window of 100 attempts and the last
   value was kept. One long stay in G drove it down by 0.8 per window.

## Decision

- **The G sector ends at the largest gap m̄ of `OpenClose`.** An open worm records that limit
  (`Worm.limit`) when it opens and owns it until it closes: `AdvanceRecede` does not recede
  beyond it, and closing takes m̄ in C from the worm, not from the move that closes it. `worm_moves` sets
  m̄ = M/2 when the potential is `is_confining` and m̄ = M - 1 otherwise. The limit and the
  sector weight define the extended ensemble; neither changes the Z-sector distribution.
- **`AdvanceRecede` acts at the head and at the tail**, each with probability 1/2. The tail
  moves are the mirror image of the head moves in imaginary time.
- **`Reshape` acts in both sectors**, on windows whose links are all present.
- **`Displace` acts in both sectors**, with the potential and pair sums over the present
  beads and links. Only `Permute` is left to the Z sector, where `Swap` replaces it in G.
- **The sector weight left by `thermalise!` is the median** of the values it went through
  since the move was built, on the grid w₀ · 1.25^k, with a target of half of the `OpenClose`
  attempts in G. The acting weight during thermalisation is still the current one.
- **Tuning resumes where it stopped.** The median is the weight that a measurement uses; the
  level of the tuning walk is kept beside it, and the next `thermalise!` continues from that
  level. Thermalising in several calls is therefore the same chain as one call of the same
  total length, bit for bit.
- **`measure!` refuses a weight that did not settle**: when the middle half of the tuning
  windows spans more than a factor of about 100, the median is not a tuned value, and
  `measure!` throws an `ArgumentError` that suggests a first weight. `thermalise!` itself does
  not throw, so a thermalisation in short pieces runs on, and a measurement cannot start from
  a weight that was only passing through (#70).

Considered and not adopted:

- **Settling by resetting the tuning walk to the median.** Measured: from a first weight of
  10⁴ on one trapped particle, 200 calls of 10³ steps left w = 2.1·10³ and reported it as
  settled, against 0.35 from one call of 2·10⁵ steps; the next measurement spent 99.98 % of
  its time in G. Each short call moves the walk a few levels and the reset pulls it back to a
  median that is anchored at the first weight.
- **The median over the windows of the current call only.** A short call then sees a few
  windows of a walk still on its way, so the result depends on how the thermalisation is cut
  into calls, and a call of a few windows has no meaningful spread to judge.
- **Forgetting windows older than a horizon.** It needs a further parameter, and it does not
  remove the dependence on the cut into calls, which comes from resetting the walk, not from
  its memory.
- **Throwing from `thermalise!`** when the weight has not settled. Every early piece of a
  thermalisation in short calls would throw, although the chain is fine and continues; the
  weight matters only once a measurement starts, which is where the check now sits.

- **m̄ = M - 1 in a trap, relying on the other changes.** Measured (docs/derivations.md
  §12.4): in the trap the exchange fraction costs 1.4 to 2.6 times as much as at M/2, the
  median stay in G doubles or more, and stays of 2·10⁴ steps remain at M = 64, because the
  delocalised stub is the equilibrium of that G sector and not a transient.
- **m̄ = M/2 for every potential.** Without confinement there is no cloud for a short stub to
  leave, and on the three square lattices M - 1 is better: the longest stays in G are 1.9 to
  2.7 times shorter, and the costs of the energy and of the exchange fraction are lower by
  factors of 1.1 to 1.7 and 1.2 to 1.4. `is_confining` is the property the stub argument needs,
  and it is already part of the potential interface; a user potential that confines but does
  not say so gets M - 1 and should set it.
- **A target of the G fraction other than one half.** Measured on eight systems
  (docs/derivations.md §12.4): 1/3 costs 1.1 to 2.0 times more for the exchange fraction;
  2/3 and 0.8 gain in some rows and lose in others, by up to 1.6 for the energy, and make the
  stays in G longer.
- **A gap-dependent sector weight C(g).** It can flatten the distribution of the gap, but
  the spread of the stub at a given gap is unchanged, so it does not remove cause 1.
- **The limit as a field of `AdvanceRecede` or of `System`.** A second copy on
  `AdvanceRecede` would have to stay aligned with `OpenClose`. On `System` it would be
  problem data that only one move reads at opening. Recording it on the worm keeps
  `OpenClose` its single source and lets every move of that worm see the same value.
- **A pooled estimate of P(G)/P(Z) per unit weight**, Σ(n_G/w)/Σn_Z over all windows, which
  is exact in equilibrium. It was implemented and measured: a stay in G during the first
  windows enters with weight 1/w, lowers w, and thereby raises the weight of the next window
  of the same stay. The weight fell by a factor 100 per window and did not recover.
- **Robbins–Monro steps of decreasing size** (by argument, not measured). A stay early in
  thermalisation moves the weight while the steps are large, and the later, smaller steps
  cannot bring it back.
- **One vote per completed stay instead of per window** (by argument, not measured). It
  bounds the influence of a long stay, but a weight that is far too large or too small
  completes no stay and so casts no vote, which needs a second, time-based rule.
- **A check in `measure!` that a worm opened or closed at all.** It would report the failure
  only after the measurement, and a weight that is merely ten times off would pass it.
- **`Displace` left to the Z sector.** Measured with the defaults on eight systems: for 24
  trapped bosons with a harmonic pair interaction `Displace` in G lowers the cost of the
  exchange fraction by a factor 1.5, and the number of further thermalisations of 10⁵ steps
  that the chains needed before their weight settled by a factor 4; on the other seven the
  costs and stays agree within twice their errors. Without it, a worm opened before the
  configuration has relaxed leaves the positions of the cycles to `Reshape` alone for the
  length of its stay.
- **A `Swap` at the tail**, the mirror image of `Swap` in imaginary time. It was implemented
  and passed the stationarity test against the exact exchange probability, and measured
  against `Swap` at twice its weight, which spends the same attempts: on the three lattices
  at the defaults the costs of the exchange fraction were 4.5 against 4.5, 5.1 against 3.9
  and 7.4 against 7.4, and the stays in G were the same. In the trap and the contact gas it
  gained nothing either. What it adds is attempts at reconnection, which a larger `Swap`
  weight gives without a second move.

## Consequences

- The random-draw order of `AdvanceRecede` changes and `Reshape` and `Displace` now also draw
  in G, so the two worm workloads were re-recorded. Chains without worm moves are
  bit-identical.
- `AdvanceRecede` takes steps of at most m̄ - 1 links. A worm with m̄ = 1 does not advance or
  recede.
- In G, a run with `Reshape` or `Displace` as its only move is valid.
- With the defaults the longest stay in G over 256 runs of 2·10⁵ steps is between 300 (the
  lattices) and 4·10³ steps (24 trapped bosons), so the `Efficiency` benchmark now runs the
  worm workloads. Stays remain broad, and the G-sector fraction of a single chain is still
  estimated from replicas in the tests.
- `is_confining` now also selects the default gap of the worm.
