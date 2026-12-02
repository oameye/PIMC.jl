# 0021: The G sector of the worm: a largest gap, moves at both ends, a median sector weight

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
  (`Worm.limit`), and `AdvanceRecede` does not recede beyond it. `worm_moves` sets
  m̄ = M/2. The limit and the sector weight define the extended ensemble; neither changes the
  Z-sector distribution.
- **`AdvanceRecede` acts at the head and at the tail**, each with probability 1/2. The tail
  moves are the mirror image of the head moves in imaginary time.
- **`Reshape` acts in both sectors**, on windows whose links are all present.
- **The sector weight left by `thermalise!` is the median** of the values it went through,
  on the grid w₀ · 1.25^k, with a target of half of the `OpenClose` attempts in G. The acting
  weight during thermalisation is still the current one.
- **`thermalise!` throws when the weight did not settle**: when the middle half of its tuning
  windows spans more than a factor of about 100, the median is not a tuned value. The
  steps are kept and a further call continues. A measurement therefore cannot start from a
  weight that was only passing through (#70).

Considered and not adopted:

- **Keeping m̄ = M - 1 and relying on the other three changes.** Measured: in the trap at
  M ≥ 64 the exchange fraction still costs 30 to 300 times more and stays of 7·10⁴ steps
  remain, because the delocalised stub is the equilibrium of that G sector and not a
  transient. On the lattice, whose potential is bounded, m̄ = M - 1 is up to 1.5 times better,
  so it stays available through `OpenClose(M - 1)`; a default must not fail in a trap.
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
- **Robbins–Monro steps of decreasing size** (by argument, not measured). A stay early in thermalisation moves the
  weight while the steps are large, and the later, smaller steps cannot bring it back.
- **One vote per completed stay instead of per window** (by argument, not measured). It bounds the influence of a long
  stay, but a weight that is far too large or too small completes no stay and so casts no
  vote, which needs a second, time-based rule.
- **A check in `measure!` that a worm opened or closed at all.** It would report the failure
  only after the measurement, and a weight that is merely ten times off would pass it.
- **`Displace` in G.** `Reshape` already relaxes every worldline away from the gap; a rigid
  shift of a cycle that carries the worm needs its own weight change over present beads only.
  Left open in #16.
- **A tail `Swap`.** Not needed for the measured stays; left open in #16.

## Consequences

- The random-draw order of `AdvanceRecede` changes and `Reshape` now also draws in G, so the
  two worm workloads were re-recorded. Chains without worm moves are bit-identical.
- `AdvanceRecede` takes steps of at most m̄ - 1 links. A worm with m̄ = 1 does not advance or
  recede.
- In G, a run with `Reshape` as its only move is valid.
- With the defaults the longest stay in G over 64 runs of 2·10⁵ steps is about 2·10³ steps,
  so the `Efficiency` benchmark now runs the worm workloads. Stays remain broad, and the
  G-sector fraction of a single chain is still estimated from replicas in the tests.
- The default m̄ = M/2 gives up to a factor 1.5 in the exchange fraction on the lattice
  against m̄ = M - 1.
