# 0055: AdvanceRecede advances and recedes the worm by a whole worldline in the grand-canonical ensemble

Status: accepted. Extends 0030 and follows the lead recorded in 0046.

## Context

In the grand-canonical ensemble N changed only through Insert and Remove of `OpenClose`
(0030, docs/derivations.md §12.8), and Remove acts only when the open worldline is a particle
of its own. Every accepted insert is matched by an accepted remove, so the rate of changes of N
is bounded by P(own | G), the fraction of the G sector in which the worm is a one-particle
cycle. 0046 measured it at 0.085 at ⟨N⟩ = 20 and 0.034 at ⟨N⟩ = 43 in contact-interacting
clouds, showed that no proposal of the inserted worldline can lift that bound, and recorded
the lead: a pair of transitions that adds a worldline to the open chain, or takes one out of
it, wherever in an exchange cycle the worm sits.

Adding M links to an end of the open worldline by a free walk is an advance of the worm by
M links: the new links lie on M distinct slices, fill one worldline's worth of storage, and
leave the gap where it was. Removing M links from an end is a recede. In the thesis's
grand-canonical worm, which weighs every present link with e^{τμ}, advancing and receding
change the length of the worm and N follows when it closes; with the weight e^{βμn} C(n) of
0030 only whole worldlines carry μ, so only a step of M links changes N.

## Decision

- **A step of `AdvanceRecede`, not a new move.** In the grand-canonical ensemble the step k is
  drawn from 1..K and M, each with probability 1/(K + 1), K = min(slices, m̄ - 1); k = M
  advances or recedes by a whole worldline at the chosen end. The verb keeps its meaning: the
  worm grows or shrinks at an end by a free walk or by deleting links. Deletion test: a
  separate move would repeat the choice of the end and the direction, the walk and the
  acceptance bookkeeping of `AdvanceRecede`, and a user would need to know that two moves
  advance a worm. The canonical ensemble draws exactly the random numbers it drew before.
- **Acceptance** A = min(1, e^{βμ} n/(n + 1) e^{-τΣV_new + Σu_new}) for the advance from n
  stored worldlines, and the inverse ratio for the recede, which is allowed only when the
  worm's cycle spans two particles or more (docs/derivations.md §12.10). n/(n + 1) is
  C(n + 1)/C(n); the walk cancels the kinetic weight; V is the bead potential of the action.
  An advance at the capacity is refused, as an insert is.
- **The relabelling is owned by `System`.** `splice_worldline!` inserts particle N + 1 after
  the particle whose chain the new beads start on and gives it the beads and successor from
  the splice slice on; `excise_worldline!` is its inverse and frees the slot through
  `relabel_last!`, which `remove_worldline!` now shares. Both move a worm head that lies on
  the moved beads, so the moves never relabel anything themselves.
- **Adopted in every grand-canonical move set**, the default (`worm_moves`) included, on the
  measurement below.

## Measurement

Unit trap, `ContactInteraction(2.0; rmax = 3.0)`, d = 2, β = 1, M = 10, L = 16, capacity 64
(μ ≤ 4) or 80 (μ = 6): the dense clouds of 0046 and its dilute case. Each chain thermalised
1.5·10⁵ steps and measured 10⁷ steps, every tenth sampled; four seeds per row, ranges over the
seeds. "Before" is the code of 0046, "after" this change with the same move tuple. The sets
are the one of 0046, `(OpenClose(5; weight = 4), AdvanceRecede(3), Swap(4), Reshape(4),
Displace(1.0))`, the same with `AdvanceRecede(3; weight = 4)`, and `worm_moves(s)`. τ_int is
in steps, from the blocked error (steps / 2n_eff); 1/(err² t) is the efficiency at fixed error
in s⁻¹, with t the measured CPU time, which the change leaves within the spread of the seeds.

| system | set | code | τ_int(N) | τ_int(E) | 1/(err² t), N | 1/(err² t), E |
|---|---|---|---|---|---|---|
| μ = 6, ⟨N⟩ = 43 | 0046 | before | 9600 to 11400 | 5800 to 7000 | 0.072 to 0.101 | 0.0018 to 0.0025 |
| | | after | 3400 to 4700 | 2500 to 2900 | 0.19 to 0.26 | 0.0048 to 0.0053 |
| | AdvanceRecede at weight 4 | after | 2200 to 2700 | 1900 to 2500 | 0.36 to 0.45 | 0.0063 to 0.0085 |
| | `worm_moves` | before | 12300 to 18600 | 7400 to 10100 | 0.058 to 0.087 | 0.0017 to 0.0022 |
| | | after | 3300 to 3600 | 2100 to 2700 | 0.28 to 0.30 | 0.0056 to 0.0072 |
| μ = 4, ⟨N⟩ = 20 | 0046 | before | 2300 to 3100 | 1270 to 1410 | 1.22 to 1.83 | 0.079 to 0.090 |
| | | after | 1260 to 1690 | 800 to 1070 | 2.3 to 3.2 | 0.10 to 0.14 |
| | AdvanceRecede at weight 4 | after | 930 to 1060 | 730 to 890 | 4.3 to 5.4 | 0.15 to 0.19 |
| | `worm_moves` | before | 4300 to 5200 | 2100 to 2600 | 0.91 to 1.12 | 0.051 to 0.057 |
| | | after | 1140 to 1920 | 750 to 1320 | 2.4 to 4.2 | 0.094 to 0.17 |
| μ = 1, ⟨N⟩ = 2.3 | 0046 | before | 119 to 155 | 74 to 86 | 1410 to 1780 | 155 to 184 |
| | | after | 106 to 139 | 63 to 88 | 1520 to 1870 | 149 to 210 |
| | AdvanceRecede at weight 4 | after | 100 to 117 | 77 to 110 | 2040 to 2460 | 138 to 209 |
| | `worm_moves` | before | 227 to 295 | 110 to 130 | 820 to 1110 | 124 to 145 |
| | | after | 148 to 176 | 85 to 95 | 1370 to 1580 | 156 to 174 |

With the same move tuple the efficiency at fixed error rises by a factor of about 2.6 in ⟨N⟩
and 2.3 in the energy at ⟨N⟩ = 43, by about 1.8 and 1.4 at ⟨N⟩ = 20, and stays within the
seeds in the dilute case. With the default set the factors are about 4 and 3 at ⟨N⟩ = 43, about
3 and 2 at ⟨N⟩ = 20, and 1.5 and 1.2 in the dilute case. No row loses. The acceptance of
`AdvanceRecede` as a whole falls from 0.40 to 0.37, 0.49 to 0.46 and 0.61 to 0.50 in the default
set, because a recede of an own worldline is refused. The gain at ⟨N⟩ = 43 is below the factor
11 that 0046 projected from the acceptance alone: once N mixes through the cycles the energy
and N are limited by the remaining worm moves, as τ_int(E) ≈ τ_int(N) shows.

## Not adopted

- **A separate move type** (`AdvanceRecedeWorldline` or a verb of its own). See the deletion
  test above; it would also add a public name for what users already call advancing a worm.
- **A keyword for the probability of the whole-worldline step.** The weight of
  `AdvanceRecede` already sets how often the step is tried: at weight 4 instead of 1 the dense
  clouds gain another factor of about 1.6 to 1.9 in ⟨N⟩ and the dilute case loses nothing. A
  keyword would be a second knob for the same rate. The default weights of the worm moves are
  those of 0018; a change of them is left to a measurement of every move together.
- **Whole worldlines at the tail only**, as the lead in 0046 described it. The head is the
  mirror image in imaginary time; doing both keeps the four (end, direction) choices of
  `AdvanceRecede` symmetric and doubles the attempts at no cost in code beyond the choice of
  the splice point.
- **The thesis's e^{τμ} per present link**, under which every advance and recede changes the
  weight by e^{±kτμ}. 0030 keeps e^{βμn} C(n), under which partial steps are μ-independent;
  only the whole-worldline step needed μ.

## Consequences

- Grand-canonical chains differ from what they were; canonical chains are bit-identical. Of
  the golden files only the grand-canonical ones, `grand_canonical_N2_M10` and
  `grand_canonical_lattice_N2_M8`, are re-recorded.
- `bridge_a`, `old_a` and `pot_a` of the workspace hold M + 1 columns, the walk of a whole
  worldline with its starting bead, and `commit_pairs!` and `cached_window_action` accept
  chains of M links.
- The near lists of ADR 0043 write only the pairs a move evaluated, so every other pair of a
  link must hold its exact zero already. The splice starts the new particle at zero, as Insert
  does, and zeroes the new links of the particle it splices into; the recede at the head
  clears the link out of the new head, as the recede by part of a worldline does.
- `test/moves/detailed_balance_grand_canonical.jl` tests the step dominating its chain against
  the exact finite-M references, and `test/moves/grand_canonical.jl` checks every cache after
  every step.
