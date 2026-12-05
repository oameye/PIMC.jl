# 0043: Moves loop over a list of near particles; no cell list

Status: accepted

## Context

Issue 46 asked for a per-time-slice cell list owned by `System`, as in `LookupTable` of DelMaestroGroup/pimc, because the pair updates scan every other worldline and a sweep then costs O(N²) at a fixed interaction range. The scan has two parts. The distance test of `mark_near!` (and of `apart` in `Displace`) compares the moved window with the bound of every worldline once per move (ADR 0004). The loops that use its result ran over all N particles once per link: `pair_sum_trial!` tested a flag and wrote a zero for every particle out of range, `cached_pair_sum` read N cache entries, `commit_pairs!` wrote 2N entries on acceptance, and `Displace` wrote M zeros of the trial buffer for every particle out of range of every cycle member and committed 2NM entries.

A cell list replaces only the distance test. Before choosing one, the cost of each part was measured.

## Measured

Two fixed-density workloads, the box side growing as √N (`benchmark/scaling.jl`, "Particles at fixed density"): a contact gas (`ContactInteraction(1.0; rmax = 1.5)`) in a homogeneous box at density 1/4, M = 20, β = 2, and the same interaction on `OpticalLattice(4.0, lattice_angles(1); scale = 0.5)` at filling one, M = 40, β = 4. A sweep is N(1 + M/2) steps of `canonical_moves`, one `Displace` and M/4 attempts of each window move per particle. Julia 1.13.4, one thread, 12 cores with a load average of 1.1 to 1.9 from other work; base (`origin/main`) and this change alternated over three rounds in separate processes, twice, minimum of each. Both versions sample bit-identical chains, so they time the same trajectory.

Per window move at N = 256 on `origin/main`, the distance test took 0.8 µs, the per-link loops over all particles about 0.4 µs per link plus 12 to 15 µs for an accepted commit of a tuned window of 19 to 25 links, against 13 to 19 µs for a whole `Reshape` attempt: the loops, not the distance test, were most of the cost. A window lists on average 15 of 16 particles at N = 16, 21 of 64 and 20 of 256 in the box, and 16 of 16, 33 of 64 and 32 of 256 on the lattice.

Sweeps per second:

| workload | N | before | after | gain |
|---|---|---|---|---|
| contact box | 4 | 18 052 | 17 835 | ×0.99 |
| | 16 | 1 500 | 1 469 | ×0.98 |
| | 64 | 157 | 179 | ×1.14 |
| | 144 | 47.8 | 63.1 | ×1.32 |
| | 256 | 16.7 | 27.6 | ×1.65 |
| contact lattice | 4 | 4 902 | 4 797 | ×0.98 |
| | 16 | 508 | 491 | ×0.97 |
| | 64 | 38.5 | 41.2 | ×1.07 |
| | 144 | 10.7 | 13.7 | ×1.28 |
| | 256 | 2.3 | 5.0 | ×2.22 |

The scan starts to dominate between N = 64 and N = 144 on both workloads: below, nearly every particle is in range of a window and there is nothing to skip. The tracked workloads (N ≤ 16, 1000 steps of their move sets) change by -2.3 % (`defaults_N3_M12`) to +1.1 %, most within 1 %.

After this change the distance tests of `mark_near!` and `apart`, the only part a spatial structure could remove, are 2 %, 4 % and 11 % of a box sweep at N = 16, 64 and 256, and 1 %, 3 % and 13 % on the lattice. The permutation weights of `Permute` (two torus propagators per particle and configuration) are 9 to 33 %, and `Displace` of long exchange cycles, whose pair links within the cycle are recomputed (ADR 0017), dominates the lattice at N = 256 (mean cycle 39).

## Decision

- `mark_near!` writes the near particles in ascending order to `Workspace.near`, their count to `Workspace.nnear`. A system that does not prune keeps the identity list and only sets the count to N.
- `pair_sum_trial!`, `cached_pair_sum` and `commit_pairs!` loop over that list. `Displace` lists, in a column of `Workspace.partners`, the partners of every cycle member that `apart` does not rule out and the other members of its cycle, and `commit_worldline_pairs!` writes those alone.
- A particle off the list has an exact zero pair action before and after the move: out of range, by the `interaction_range` contract of ADR 0004, or with an absent link. The cache must then already hold that zero, so its invariant gains one clause: a pair with an absent link holds zero, not a stale value. `clear_links!` zeros the links a move makes absent (opening a worm, receding it at either end, and the link out of the new head of `Swap`); `insert_worldline!` starts the new particle at zero; `Displace` stores zero for absent links, within its cycle as well. `check_invariants` checks the zeros bit for bit with the rest of the cache.
- The sums keep the order of a scan over all particles and drop only exact zeros, so every acceptance and the chain are bit-identical: the golden records are unchanged, and `test/moves/pruning.jl` compares pruned chains with unpruned ones (every particle listed) in a trap and in a box of 24 bosons where a window lists few of them, for the canonical, worm and grand-canonical moves, with `check_invariants` after every step.
- `cached_window_action`, which the worm moves read when they remove links and propose no beads, keeps its loop over every particle, and since the absent links hold zero it reads the whole contiguous column without testing which links are present. A first version listed the near ones and zeroed the whole gap at every change of the worm; the worm workloads at N = 4 were then 2.6 to 3.6 % slower than `origin/main`, against at most 1.4 % now.
- One path for every interaction: a system without a finite range lists every particle. No switch between a list and a full scan.

## Not adopted

- A per-slice cell list (`LookupTable`). It removes the distance test only, at most 11 to 13 % of a sweep at N = 256 after this change and 2 % at N = 16, and adds state to `System` that every writer of positions (`write_chain!`, `move_worldline!`, `exchange_tails!`, `insert_worldline!`, `remove_worldline!`) must update bead by bead, an O(1) cost per written bead on every accepted move at every N. A per-link test on the slice would also skip by bead and not by worldline, so `Displace`, which sums partner by partner over all links, would sum in a different order than now and lose bit-identity with the recorded chains.
- Per-worldline bounding boxes on a grid matching the bounding radii. It also replaces only the distance test, and the bounds of exchange cycles are large and change with every accepted move.
- A Verlet list with a skin. The bounds grow and shrink with every regrowth, so the list would be rebuilt often, and it saves the same distance test.
- A runtime switch to the full scan at small N. The loss at N = 16 is 2 to 3 % on the dense fixed-density workloads and at most 2.3 % on the tracked ones, below what a second implementation of every pair loop would be worth.

## Consequences

- Memory gains N² integers for the partner lists of an interacting system, against the 2N²M floats of the cache and trial buffer.
- At fixed density the per-link work is now proportional to the particles in range. What remains of order N per move is the distance test, the permutation weights of `Permute` and `Swap` and the contiguous reads of `cached_window_action` and `clear_links!`; the permutation weights are part of the proposal and cannot be truncated without changing the sampled chain (see below).
- ADR 0017 described the entries of absent links as stale; they are now zero.

## The order-N costs left after the near lists

Issue 46 kept four costs that still scale with N per update. Each was measured on the fixed-density workloads at N = 16, 64 and 256, on the same contact gas in the box with `worm_moves` (one sweep as above, thermalised over 40 sweeps), and on the 15 tracked workloads (1000 steps with their measurements). Julia 1.13.4, one thread, 12 cores shared with other jobs (load average 4 to 11); base (`origin/cell-lists`) and candidate alternated over three rounds in separate processes, minimum of three runs each, and the instructions retired in user space counted once per run (`LinuxPerf`), which the load does not move.

Work per sweep on the base, counted by instrumenting a copy:

| workload | N | links within a shifted cycle | of them not apart | tail entries swapped | of them near | `clear_links!` writes | of them nonzero |
|---|---|---|---|---|---|---|---|
| box | 64 | 67 670 | 49 790 | 104 780 | 39 391 | | |
| | 256 | 67 920 | 59 675 | 1 964 182 | 166 163 | | |
| lattice | 64 | 246 680 | 181 330 | 542 314 | 322 012 | | |
| | 256 | 6 237 210 | 1 878 510 | 8 712 454 | 1 384 577 | | |
| worm box | 64 | 66 880 | 30 245 | 209 374 | 165 450 | 47 488 | 726 |
| | 256 | 36 045 | 26 150 | 1 984 502 | 487 688 | 728 320 | 3 256 |

### Decision

- `Displace` skips a pair of members of its cycle that `apart` places out of range by more than the rounding of the shift, `shift_rounding(s, step) = 4√dim eps(L + step)`. `wrap(x + δ, L)` with |δ| ≤ step moves a coordinate by at most 1.5 ulp of L + step away from x + δ, so the separation of two shifted beads changes by at most 3√dim ulp; the bound depends on the step so that it holds for every step `Displace(step)` accepts, not only for the steps up to L/2 that `tune!` leaves; every link of the pair starts beyond R before and after, its trial and cached actions are exact zeros, and the member does not list the other as a partner (docs/derivations.md §7). This is the cost of long exchange cycles: the pairs within a cycle of 39 members on the lattice at N = 256 fell to 30 %.
- `exchange_tails!` swaps the rows of a particle only when it is not apart from both exchanged worldlines; one apart from both holds zero against each. The test reads the bounds before the beads are exchanged. The entries swapped fell to 8 % (box) and 16 % (lattice) at N = 256.
- `cached_window_action` sums the whole column of the cache without testing `link_present`, since an absent link holds zero, and `clear_links!` writes only the entries that are not zero already. `cached_window_action` keeps its read of every particle: listing the near ones costs a distance test per particle, more than the read it saves at the gaps the worm moves remove.
- `Permute` and `Swap` keep the normalised weights exp(lw - max) from `normalise_weights!` and draw the partner from them, instead of computing every exponential a second time.

Every change drops exact zeros or reuses equal values only, so the chains are bit-identical: the golden records are unchanged, every fixed-density chain above (box, lattice and worm box at N = 16, 64, 256 after 4 sweeps) hashes equal to the base, and `test/moves/pruning.jl` gains a dense box whose `Displace` moves cycles of four and more particles with members out of range of each other.

Sweeps, time (base → after) and instructions (after / base):

| workload | N | base ms | after ms | speed-up | instructions |
|---|---|---|---|---|---|
| box | 16 | 13.46 | 13.63 | ×0.99 | 0.998 |
| | 64 | 33.34 | 33.06 | ×1.01 | 0.970 |
| | 256 | 37.71 | 36.82 | ×1.02 | 0.969 |
| lattice | 16 | 44.66 | 44.99 | ×0.99 | 1.000 |
| | 64 | 99.07 | 99.12 | ×1.00 | 0.961 |
| | 256 | 226.7 | 179.4 | ×1.26 | 0.783 |
| worm box | 16 | 10.06 | 10.15 | ×0.99 | 0.998 |
| | 64 | 15.77 | 15.71 | ×1.00 | 0.976 |
| | 256 | 24.92 | 24.47 | ×1.02 | 0.958 |

The times are per 20, 4 and 1 sweeps at N = 16, 64 and 256. With `Permute` alone, `exchange_tails!` makes the move ×1.05 (box) and ×1.11 (lattice) faster at N = 256. The tracked workloads change by -2.0 % to +4.5 % in time, within the spread of the runs, and by -1.1 % to +0.5 % in instructions; the largest increase is the distance test of `exchange_tails!` on the trapped contact gases with every particle in range.

### Not adopted

- A restricted candidate set for the permutation weights of `Permute` and `Swap`. After the changes above they are 23 % of a box sweep at N = 256 and 10 % of a lattice sweep, and a few percent at N ≤ 64. A candidate set changes the proposal: the forward and the reverse probability need the normalisation over the candidate sets of both configurations in the acceptance, with a derivation and a stationarity test against exact finite-M results. Without a spatial structure, which this ADR declines, the candidates are still found by a scan over all N particles that computes the minimum-image separation, the main cost of a weight whose images vanish; the restriction then saves only the image sums near half a box and the exponentials, at most about half of the weights, ×1.1 on the box at N = 256 and ×1.05 on the lattice, and nothing at small N. That is not worth a second proposal to derive and validate.
- A bound around a whole cycle tested before the members' `apart` tests in `Displace`. The tests are 4 % of a lattice sweep at N = 256, and a long cycle spans much of the box, so the bound would rarely rule out a particle.
- A near list for `exchange_tails!` that keeps its loop over slices outside the loop over particles (better locality on the strided row). It needs a second list buffer, because the near list of the move is still read by `commit_pairs!` after the exchange, for a gain the instruction counts do not show.
