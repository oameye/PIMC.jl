# 0018: Default move weights

Status: superseded by ADR 0048 (the rule max(1, M/4))

## Context

`measure!` picks a move with probability proportional to its `weight`. Any positive weights sample the same distribution, so the default sets are free to choose them for efficiency. `Displace` moves every bead of a permutation cycle, while the other moves act on a window of beads. At equal weights `Displace` took 86 % of the time of a step on the lattice workload.

The gain of weighting every window move by k, measured as the energy error squared times CPU time at equal weights divided by the same at weight k, was scanned over k from 2 to 64, over bead counts M from 8 to 128, and over six systems (docs/derivations.md §2). The scan shows a plateau and no optimum: for M ≥ 16 the gain rises to a level set by the system (about 1.5 for harmonic systems, 2 for the contact gas, 5 for the lattice) and stays there. At M = 10 the two smallest systems lose from k = 8 on.

## Decision

- `canonical_moves` and `worm_moves` give every window move the weight max(1, M/4) and `Displace` the weight 1.
- The rule is empirical: it is the largest tested form that loses efficiency in no measured system. It is not derived from a cost balance. The default window is M/4 beads, so the cost of a window move relative to a displacement does not depend on M.
- A move built by hand keeps weight 1 unless given one.
- `benchmark/move_weights.jl` reproduced the scan; ADR 0048 deletes it with the rule. The benchmark group `Efficiency` tracks the time for the canonical default set to bring the energy to 1 %.

Considered and not adopted:

- A constant weight. A constant of 8 or more loses 5 to 30 % on the smallest systems at M = 10, where a window is two beads. A constant of 4 or less gives up a factor of two on the lattice.
- A larger slope, such as M/2 or M. It would gain on the lattice at small M (about 5 against 3 at M = 25) but reaches the losing range of the small systems.
- Weights from measured cost per attempt, chosen during thermalisation. This is the proper form of a cost balance, and with it sizes and weights would be tuned together. It belongs to the tuning of move parameters for efficiency (#10).
- Separate weights per window move. The scan varied them together. The worm scan (one system) shows gains between 1.0 and 1.6 with no trend in k, which does not resolve a difference between the moves.

## Consequences

- The weights change the order of random draws of every chain that uses a default set, so the recorded run of the default workload was re-recorded.
- The rule is known to leave efficiency unused on lattice systems with few beads, and its evidence for the worm set is one system. Both are open in #10.
- The `Efficiency` group leaves out worm workloads, because the worm set can stay in the G sector long enough to leave the energy without a sample (#16, #51).
