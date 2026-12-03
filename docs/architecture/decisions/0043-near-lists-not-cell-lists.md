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
- `cached_window_action`, which the worm moves read when they remove links and propose no beads, keeps its loop over every particle. A first version listed the near ones and zeroed the whole gap at every change of the worm; the worm workloads at N = 4 were then 2.6 to 3.6 % slower than `origin/main`, against at most 1.4 % now.
- One path for every interaction: a system without a finite range lists every particle. No switch between a list and a full scan.

## Not adopted

- A per-slice cell list (`LookupTable`). It removes the distance test only, at most 11 to 13 % of a sweep at N = 256 after this change and 2 % at N = 16, and adds state to `System` that every writer of positions (`write_chain!`, `move_worldline!`, `exchange_tails!`, `insert_worldline!`, `remove_worldline!`) must update bead by bead, an O(1) cost per written bead on every accepted move at every N. A per-link test on the slice would also skip by bead and not by worldline, so `Displace`, which sums partner by partner over all links, would sum in a different order than now and lose bit-identity with the recorded chains.
- Per-worldline bounding boxes on a grid matching the bounding radii. It also replaces only the distance test, and the bounds of exchange cycles are large and change with every accepted move.
- A Verlet list with a skin. The bounds grow and shrink with every regrowth, so the list would be rebuilt often, and it saves the same distance test.
- A runtime switch to the full scan at small N. The loss at N = 16 is 2 to 3 % on the dense fixed-density workloads and at most 2.3 % on the tracked ones, below what a second implementation of every pair loop would be worth.

## Consequences

- Memory gains N² integers for the partner lists of an interacting system, against the 2N²M floats of the cache and trial buffer.
- At fixed density the per-link work is now proportional to the particles in range. What remains of order N per move is the distance test, the permutation weights of `Permute` and `Swap`, `exchange_tails!` and the reads of `cached_window_action`; the permutation weights are part of the proposal and cannot be truncated without changing the sampled chain.
- ADR 0017 described the entries of absent links as stale; they are now zero.
