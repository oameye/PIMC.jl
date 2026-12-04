# 0041: Move sizes keep their acceptance tuning

Status: accepted

## Context

During `thermalise!`, `Displace` moves its step towards 40 to 60 % acceptance and `Reshape` its largest window towards 60 to 80 %; both are frozen in `measure!` (derivations §2). Issue #10 asks whether an efficiency objective, such as acceptance × displacement² per unit cost or decorrelation per CPU second, would reach better sizes. A tuning rule is worth replacing only if the sizes it would reach sample faster than the sizes the present rule reaches, so the headroom was measured first: the efficiency of fixed sizes around the tuned ones.

### Method

Three systems with the canonical default set (`canonical_moves`, window moves at weight max(1, M/4), ADR 0018): the workloads `lattice_N16_M100` (square lattice, N = 16, M = 100, β = 4) and `contact_N8_M20` (trapped contact gas, N = 8, M = 20, β = 2), and a ring lattice like those of the thesis (`OpticalLattice(4.0, lattice_angles(25); scale = 0.5)`, 2D, N = 16, M = 50, β = 4, L = 10).

Each replica is built with its own seed, thermalised with the present tuning for 10⁵ steps, given new moves with the sizes under test (`Permute` and the weights unchanged), run 2·10⁴ steps without observing, and then measured for S = 2·10⁵ steps. The energy cost in steps is computed two ways over the replicas: Var(replica mean) × S, which needs no autocorrelation estimate and has a relative error of √(2/(R-1)) (15 % at R = 96), and ⟨error²⟩ × S from `estimate`, which is far less noisy but rests on the blocking analysis of each replica. A cost in steps is converted to a cost in time with the time per step of the same sizes, measured afterwards in one serial process on one thread, all sizes alternated over four rounds of 10⁵ steps (first round dropped). The replicas ran six processes at a time on a machine shared with other benchmark jobs (load average 4 to 8 on 12 cores), so only their step counts are used, not their times. Gain = cost × time per step of the tuned sizes / the same of the candidate; above one, the candidate is faster.

### Tuned sizes

After 6·10⁵ thermalisation steps, three seeds each: lattice step 0.27 to 0.30 at 48 % acceptance, window 95 to 98 (M - 1 = 99) at 70 %; contact step 0.41 to 0.50 at 48 to 50 %, window 18 to 19 (M - 1 = 19) at 72 %. On the ring lattice the window stays at M - 1 = 49 with 88 % acceptance. After the 2·10⁴ steps of the `Efficiency` benchmark the lattice step is still 1.3 to 1.5 at 25 % acceptance (`Displace` gets one attempt in 51 steps, so about four tuning windows of 100 attempts), and the window has reached 63 to 65.

### Measured

Cost in steps from one set of R = 96 replicas, time per step, and gain over the tuned sizes from ⟨error²⟩ × S. The rows marked * compare the tuned sizes and the candidate over three seed sets, R = 288 each:

| system | sizes | acceptance | Var·S | ⟨error²⟩·S | µs/step | gain |
|---|---|---|---|---|---|---|
| lattice | tuned (step 0.34, window 99) | 0.44, 0.72 | 17100 | 16230 | 3.56 | 1 |
| | step 0.15 | 0.70 | 19480 | 15860 | 3.52 | 1.04 |
| | step 0.6 * | 0.27 | 1.07 ± 0.13 † | | 3.50 | 1.02 ± 0.01 |
| | step 1.2 * | 0.25 | 1.08 ± 0.13 † | | 3.51 | 0.99 ± 0.01 |
| | window 50 | 0.80 | 18970 | 21140 | 3.12 | 0.88 |
| | window 25 | 0.87 | 31460 | 27630 | 2.83 | 0.74 |
| | window 10 | 0.94 | 36440 | 36720 | 2.69 | 0.59 |
| contact | tuned (step 0.46, window 19) | 0.50, 0.72 | 3016 | 3199 | 5.35 | 1 |
| | step 0.25 | 0.66 | 2874 | 3122 | 5.41 | 1.01 |
| | step 0.9 * | 0.31 | 1.30 ± 0.18 † | | 5.15 | 1.05 ± 0.01 |
| | step 1.8 * | 0.15 | 1.08 ± 0.14 † | | 4.99 | 1.07 ± 0.01 |
| | window 10 | 0.83 | 3289 | 4122 | 4.65 | 0.89 |
| | window 5 | 0.90 | 4495 | 5579 | 4.36 | 0.71 |
| ring lattice | tuned (step 1.69, window 49) | 0.50, 0.88 | 5929 | 6574 | 3.68 | 1 |
| | step × 0.5 | 0.63 | 6535 | 6635 | 3.67 | 0.99 |
| | step × 2 | 0.41 | 5755 | 6229 | 3.66 | 1.06 |
| | step × 4 | 0.40 | 7317 | 6450 | 3.66 | 1.02 |
| | window 25 | 0.93 | 11790 | 10230 | 3.12 | 0.76 |
| | window 12 | 0.96 | 28970 | 13880 | 2.84 | 0.61 |

† Gain from Var·S, with a bootstrap error over replicas, in place of the cost. The ⟨error²⟩ gains carry bootstrap errors of 1 to 2 %; their systematic error (the blocking analysis of one replica) is common to the sizes of one system only as far as their autocorrelation times are alike, so differences of a few per cent are not resolved.

What the table shows:

(i) **`Displace`: the energy is insensitive to the step.** Over a factor of 8 to 12 in the step, with acceptance from 0.15 to 0.70, the energy cost of every system changes by less than 7 % in ⟨error²⟩ × S. The noisier Var·S agrees: its largest gain, 1.30 ± 0.18 at step 0.9 on the contact gas, is 1.7σ from one, and the same step on new seeds alone gives an ⟨error²⟩ gain of 1.03 ± 0.02. At the default weights one step in 2 max(1, M/4) + 1 is a `Displace`, and the energy relaxes through the window moves. The largest gains, 1.05 and 1.07 on the contact gas at a third and a sixth of the acceptance, come from a time per step 4 to 7 % lower (a rejected displacement stops its pair sum earlier), not from fewer steps, and are of the size of the timing noise on this machine. On the lattice, lower acceptance gains nothing.

(ii) **`Reshape`: the window sits at its bound, which is the best tested size.** Longer windows lower the cost in steps faster than they raise the time per step on all three systems, so M - 1 beats every shorter window by 1.1 to 1.7. The acceptance at M - 1 is 0.72, 0.72 and 0.88, above the lower edge of the 60 to 80 % window, so the present rule already drives the window to M - 1 and keeps it there.

## Decision

- `Displace` and `Reshape` keep their acceptance windows; `Swap` and the worm windows stay fixed. No efficiency objective replaces them: on the lattice, contact and ring-lattice systems, no fixed size around the tuned one improves the energy error at fixed time by more than the 5 to 7 % that timing noise can account for, so no tuning rule can win by more.
- The acceptance windows remain the readable meaning of `acceptance_rate` and `move_size`, and the golden chains are unchanged.

## Not adopted

- **Expected squared jump distance (acceptance × step²) for `Displace`.** On both lattices the acceptance levels off at 0.25 and 0.40 for steps beyond one period, since a jump of a whole period lands in an equivalent well, so the objective grows as step² and would drive the step to L/2, where the energy gains nothing (table, step × 4). Its gain in a smooth potential (contact gas) is within the noise.
- **A lower acceptance target for `Displace`** (20 to 40 %). Up to 7 % on the contact gas, entirely through the time per step, nothing on the lattices.
- **An efficiency objective for the `Reshape` window** (accepted beads moved, or acceptance × m², per cost ∝ m). Wherever the window was measured, such an objective would also rise up to M - 1, the bound the present rule reaches already, so it would give the same chains.
- **A learned distribution over the window length m.** The window m is drawn uniformly from 2 to the tuned bound. The table bounds what a distribution weighted towards long windows could gain: from window 50 to 99 on the lattice (mean m from 26 to 50) the gain is 1.14. A distribution with mean m near M - 1 was not measured.
- **Wall-clock time as the tuning signal.** It would make tuned sizes, and with them every chain, depend on the machine and its load, which breaks the reproducibility of seeded runs and the golden files.

## Consequences

- Issue #10 stays open for what this record does not settle: weights from the measured cost per attempt (ADR 0018; on the lattice at M = 25 the rule max(1, M/4) gains about 3 where 5 is available), separate weights per worm move with `Swap` first (issue comments of #10: twice its weight lowers the exchange cost on the three lattices at an equal or up to 1.4 times higher energy cost), and a window distribution weighted to long windows.
- With 2·10⁴ thermalisation steps, as in the `Efficiency` benchmark, the lattice step has not settled and the window has reached about two thirds of M. By (i) and the table the cost of this is at most about 10 % (window 50: gain 0.88).
