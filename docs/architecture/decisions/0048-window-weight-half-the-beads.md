# 0048: Window moves take max(1, M/2) attempts per displacement

Status: accepted (replaces the rule of ADR 0018)

## Context

`canonical_moves` and `worm_moves` gave every window move (`Reshape`, `Permute`, `OpenClose`, `AdvanceRecede`, `Swap`) the selection weight max(1, M/4) against 1 for `Displace` (ADR 0018). That rule came from a timing scan of single runs on a loaded machine. Issue #10 left open whether a better fixed rule, weights set during `thermalise!` from the measured cost of each move, or separate weights per worm move would sample faster, for the energy and for the exchange fraction, on the shipped kinds of system. ADR 0041 settled the move sizes, and ADR 0053 added a constraint: on deep lattices `Displace` is a canonical move that carries whole worldlines, so a weight change must not slow the relaxation of the site occupation.

## Method

As in ADR 0041. Each configuration runs 192 replicas, each with its own seed, thermalised for 10⁵ steps with the weights under test (the worm set until its sector weight has settled), run 2·10⁴ steps without observing and measured for S = 2·10⁵ steps. The cost in steps is ⟨error²⟩ × S of `ThermodynamicEnergy` and of `PermutationCycles`, with a bootstrap error over replicas. Var(replica mean) × S agrees with it: over the configurations of the scan their ratio has a median of 0.92 for the energy and 1.00 for the exchange fraction and a spread of 12 and 18 %, against the 10 % that 192 replicas give a variance. The replicas ran on a batch cluster, so only their step counts are used. The time per step was measured afterwards in one process on one thread, the weights of one system alternated over 12 rounds of 5·10⁴ steps, as the minimum over rounds, twice; the spread of the two timings is added to the error of each gain. Gain = cost × time per step at max(1, M/4) / the same at the candidate. The scripts are not part of the repository; every chain uses the public API.

Systems: the six of ADR 0018 plus 24 trapped bosons with a harmonic pair interaction, the square lattice with 36 particles and the ring lattice `OpticalLattice(4.0, lattice_angles(25); scale = 0.5)` (N = 16, M = 50, β = 4, L = 10), with the canonical set and, where §12.4 of the derivations measured them, the worm set. Every window move at k ∈ {1, M/8, M/4, M/2, M, 2M, 4M} (worm set up to 2M), and in the worm set each move separately at half and twice the old rule max(1, M/4), the others at the old rule.

## Measured

The full table is in docs/derivations.md §2. Gain over max(1, M/4), energy / exchange fraction:

| system | set | M | M/2 | M |
|---|---|---|---|---|
| trap, N = 1 | canonical | 10 | 0.96(1) | 0.89(1) |
| trap, harmonic pair, N = 2 | canonical | 10 | 0.97(2) / 0.99(2) | 0.91(2) / 0.97(1) |
| free, N = 4 | canonical | 16 | 1.01(2) / 0.92(2) | 1.03(2) / 0.83(1) |
| trap, harmonic pair, N = 24 | worm | 16 | 1.27(3) / 1.29(3) | 1.61(4) / 1.65(5) |
| contact gas, N = 8 (workload `contact_N8_M20`) | canonical | 20 | 1.12(2) / 1.09(2) | 1.19(2) / 1.14(2) |
| | worm | 20 | 1.08(2) / 1.07(2) | 1.17(2) / 1.15(2) |
| square lattice, N = 16 (workload `lattice_N16_M100`) | canonical | 100 | 1.08(2) / 1.10(3) | 1.09(2) / 1.12(2) |
| | canonical | 25 | 1.17(2) / 1.14(3) | 1.25(2) / 1.26(3) |
| | worm | 25 | 1.18(2) / 1.20(3) | 1.28(3) / 1.33(3) |
| ring lattice, N = 16 | canonical | 50 | 1.09(2) / 1.07(3) | 1.15(2) / 1.13(2) |
| | worm | 50 | 1.17(2) / 1.05(3) | 1.23(2) / 1.14(2) |

(i) **The gain is in the time per step.** From M/4 to 4M the cost in steps falls by at most 10 % on every lattice, contact gas and many-particle trap. A displacement costs 3 to 5 window moves where cycles are long and every bead has neighbours (contact gas, lattices) and 1 to 2 in the small traps, so moving attempts to the window moves cuts the time per step by up to 38 % (24 trapped bosons, worm set, k = M).

(ii) **Where `Displace` decorrelates, heavier weights lose.** In the traps at M = 10 the energy cost in steps rises by 1.47 (one particle) and 1.29 (two) from M/4 to 4M, and the exchange fraction of the free gas loses from M/2 on. ADR 0018's scan, whose losses at M = 10 set the old rule, is consistent with this. The same mode makes the error of a short run less accurate. In the trap of one particle at M = 10 the share of `Displace` attempts falls from 1/6 to 1/11, and `Displace` carries the slow centre-of-mass mode of a small trap. For the chains of `test/observables/stopping_rule.jl` (two dimensions, β = 1, 3000 steps after 2000 of thermalisation, about 200 effective samples), the pull variance of the energy over 3 × 4000 seeds is 1.216 at M/2 against 1.088 at M/4 (mean pull -0.038 against -0.005), six standard errors apart: the blocked error is about 10 % too small instead of 4 %. The estimator does not see the difference at this length, which reports 197 effective samples at M/2 and 201 at M/4, while at 3·10⁴ steps it reports 1580 against 1740 and the pull variance is 0.98 against 0.95. The effect is confined to runs not much longer than the slow mode, where the blocking levels with at least 32 blocks are too short to contain it.

(iii) **Deep lattice: the occupation.** On one particle in a cell of the ring lattice of ADR 0053 (V₀ = 4 and 6, β = 5, M = 40, `TakahashiImada`, 16 seeds of 2·10⁶ steps) the steps per site-to-site hop of the canonical set do not depend on the window weight between 5 and 80 (430 to 520 at V₀ = 4, 1.0·10⁴ to 1.3·10⁴ at V₀ = 6), nor do those of the worm set at V₀ = 6 (4.8·10³ to 5.1·10³). At V₀ = 4 the worm set hops less often at heavier weights: 670 steps per hop at k = M/4, 860 at M/2 and 1000 at M, which the energy and exchange gains of the lattice rows above already include. For the 31 contact-interacting bosons of ADR 0053 at V₀ = 6 from the random start (four canonical chains of 2·10⁷ steps per weight, site share every 5·10⁴ steps), the integrated autocorrelation time of the site share was 1.4·10⁵ to 9.1·10⁵ steps at k = M/4, 2.2·10⁵ to 3.1·10⁵ at M/2 and 3.8·10⁵ to 6.7·10⁵ at M. Each estimate rests on 400 snapshots and is uncertain by about a third, so M/2 shows no slowdown, while M points to roughly twice the steps.

(iv) **Separate worm weights trade one observable for the other.** In steps, `Swap` at twice the old rule lowers the exchange cost by 1.07 to 1.24 and raises the energy cost by 1.0 to 1.19 on all nine worm rows; `Reshape` at twice the old rule does the reverse (energy 1.10 to 1.24 better, exchange 1.16 to 1.22 worse). `AdvanceRecede` at half the old rule lowers both costs in steps by 1.04 to 1.14 and raises the time per step by 8 to 22 %, since it is the cheapest move, so it gains nothing at fixed time; at twice the old rule both costs rise by 1.1 to 1.2 and the time falls by as much. `OpenClose` at twice the old rule changes either cost by at most 8 %, and at half the old rule it raises the exchange cost by up to 1.25. No separate weight gains in both observables.

## Decision

- `canonical_moves` and `worm_moves` give every window move the weight max(1, M/2), `Displace` 1. One rule for both sets and every window move; the old rule is gone.
- On the two workloads of the acceptance criterion of #10 the energy error at a fixed time improves: by 1.12(2) on `contact_N8_M20` and 1.08(2) on `lattice_N16_M100`, and the exchange fraction by 1.09(2) and 1.10(3).
- The rule loses at most 8 % on a measured system (exchange fraction of four free bosons) and at most 4 % in the energy.
- The `Efficiency` benchmark thermalises each chain for 3·10⁵ steps instead of 2·10⁴, so that it times the tuned sizes (ADR 0041, Consequences). With the new defaults, over 16 seeds of every workload, the sizes settle by 10⁵ steps except on `lattice_N16_M100`, whose `Displace` step falls from 1.8 at 2·10⁴ steps to its tuned 0.26 to 0.30 by 3·10⁵ and whose `Reshape` window grows from 66 to 92 to 97 of 99 slices over the same span. The thermalisation is part of the untimed setup, so the tracked times change only through the sizes. 3·10⁵ steps take at most 1.8 s per chain (contact_N8_M20, one core) and 8 s summed over all workloads, so with three seeds and a few setups per benchmark the group runs about 1.5 minutes longer.

## Not adopted

- **max(1, M) or heavier.** It gains a further 1.0 to 1.3 on the many-particle rows (1.27 on 24 trapped bosons), but loses 17 % on the free gas and 11 % in the trap of one particle at M = 10, and the occupation time of the deep ring lattice roughly doubles in steps (iii). A user with a large, dense system can pass heavier weights to the move constructors.
- **Weights set during `thermalise!` from the measured cost per attempt.** The deterministic form is a work count per attempt (beads moved and pair links evaluated), which `thermalise!` would turn into weights balancing the cost of `Displace` against the window moves. (i) and (ii) show why it would not be the right target: the cost in steps is flat in the weight where `Displace` is expensive, and rises where `Displace` is cheap and carries the decorrelation, so the best weight is set by the decorrelation per attempt, which is a property of the observable and not measurable from step counts. A cost balance alone would follow the time ratio, 3 to 5 against 1 to 2 here, in the direction of the data, but the headroom over max(1, M/2) is the difference between the M/2 and M columns, at most 1.27 and below 1.1 on most rows, which is too small to carry a new tuning state, its reproducibility and its tests. Recorded as the remaining candidate on #10.
- **Separate default weights per worm move** (iv). Twice the weight of `Swap`, the candidate of the issue comments of #10, is a trade: up to 1.24 on the exchange fraction for up to 1.19 on the energy.
- **A long-range `Displace` in the canonical set** (ADR 0053). Not measured here; weights do not change that a tuned `Displace` cannot leave a deep well, and the hop rates of (iii) are independent of the window weight. It stays the measured candidate of ADR 0053.
- **Wall-clock time as a tuning signal.** As in ADR 0041, it would make chains depend on the machine and break the golden files.

## Out of scope, recorded for the issues that own them

- **Grand canonical.** The grand-canonical worm set was not scanned. PR #137 measures that a whole-worldline `AdvanceRecede` gains 1.6 to 1.9 at weight 4 against 1 in dense contact clouds at M = 10; the rule gives it 5 there.
- **Sector weight at its cap.** A worm-set chain on a square lattice with a harmonic pair interaction (N = 3, M = 8, β = 2, L = 8, seed 3) was reported to sit at the cap of the sector weight with 0.5 to 4.5 % of samples in Z. On main at this commit the same system leaves the sector weight at 0.086 and 47 % (k = 2) or 46 % (k = 8) of samples in Z, so it does not involve the move weights.

## Consequences

- Every chain built from `canonical_moves` or `worm_moves` draws its moves in a new order. The golden record of the workload that uses the defaults (`defaults_N3_M12`) was re-recorded; workloads with explicit weights are unchanged.
- The `Efficiency` benchmark measures the new defaults, and its tracked times shift for that reason.
- Short runs of a small trap report errors about 10 % too small instead of 4 % (ii). The test of the stopping rule (`test/observables/stopping_rule.jl`) keeps its bounds: on its seeds the control has a pull variance of 1.18 (1.08 at M/4) and the stopped run 1.15, below 1.1 times the control. Over three sets of 4000 seeds the ratio of the two is 0.95 to 0.98 (0.95 to 0.99 at M/4) and the difference of their mean pulls 0.045 to 0.052 (0.044 to 0.062) against the bound of 0.1, so its margins are those of M/4.
- The deep-lattice guard of ADR 0053 (`test/scenarios/optical_lattice_one_particle.jl`) reports errors of 0.0019 (canonical) and 0.0024 (worm) on its seeds, against 0.0018 and 0.0022 at M/4, and no longer sees the two `Displace` mutants of ADR 0053. Their shift of the energy falls faster than the share of `Displace` (32 chains of 10⁷ steps per case, against the transfer matrix). Omitting bead M from the acceptance shifts it by 0.0167(5) at M/4 and 0.0033(5) at M/2 with the canonical set, by 0.0046(6) and 0.0015(6) with the worm set; scaling the log ratio by 0.9 shifts it by 0.0192(5) and 0.0030(5), and by 0.0038(6) and 0.0011(6). On its own seeds the guard's pull for the canonical set falls from 9.4 and 10.9 to 0.1 and 1.9, against its bound of 4; for the worm set it was 1.7 and 3.2 already at M/4 (ADR 0053 gives shifts of 0.015 and 0.021 there, which this measurement does not reproduce) and is 0.0 and 1.5. The `Displace`-dominated stationarity tests (`test/moves/detailed_balance.jl`) build their own weights and still fail on both mutants. The guard thus no longer tests the `Displace` acceptance inside a deep well; how it should regain that is not decided here.
