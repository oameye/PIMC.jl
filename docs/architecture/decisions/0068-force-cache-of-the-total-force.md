# 0068: A force cache per slice, stale-marked by the mutators, and an O(N) change per moved bead

Status: accepted; refines ADR 0066

## Context

ADR 0066 evaluated the force term of a proposal from the positions: a move loaded each slice
it touches, summed |F_p|² over all pairs before the edit and again after it, so a moved bead
cost 2 N² pair gradients per slice. It rejected a cache of the forces or of their sum because
a sum updated term by term does not stay equal, bit for bit, to the sum recomputed from the
positions, and the exact comparison of `check_invariants` found the rounding defects of the
pair cache (0017). The cost of 3.1 (N = 8) and 3.2 (N = 32) times the primitive action is the
price of those two sums.

Moving a bead p from x to x′ changes F_p, and for every other present bead q only the pair
term of p: F_q′ = F_q + ∇U(x_q - x_p′) - ∇U(x_q - x_p). The change of Σ|F|² is therefore a
sum over N beads of the old forces and two pair gradients each, provided the old forces are
known.

## Decision

The system owns `ForceCache` (`force_cache`): the force on every present bead of every slice
(dim × M × capacity, zero for an absent bead), the sum of their squares per slice, and a
stale flag per slice. Empty without coupled forces.

- **Writers.** The mutators that write `r`, the permutation or the worm mark slices stale and
  write nothing else: `write_chain!` the slices of its beads, `set_worm!` the slices of the
  absent beads of the old and of the new worm, `exchange_tails!` the slices from its first
  and, with a worm open, all, and `move_worldline!`, `insert_worldline!`, `relabel_last!`,
  `splice_worldline!` and `excise_worldline!` all slices. `load_forces!` is the only writer
  of the cache: it recomputes a stale slice with the kernel of 0066 (`trial_force_sum`) and
  clears the flag.
- **The invariant** is that a slice that is not stale holds, bit for bit, what the kernel
  returns for it, so the energy estimator reads the sums of the cache and its value is that of
  0066. `check_invariants` compares every slice that is not stale with a recomputation.
- **The proposal.** `load_forces!` copies the cached forces of a slice into `work.forces`, and
  `move_bead!` puts a bead at a new position, present or absent, updates `work.forces` in O(N)
  pair gradients and returns the change of Σ|F|². The functions `force_change_placed`,
  `_removed`, `_inserted` and `_shifted` apply it bead by bead, so that several beads of one
  slice (Permute, a cycle of Displace) follow one another. The change is accumulated as a sum
  of differences, not as the difference of two sums.
- **One source of the forces.** The estimators read the same cache: `observed_slice` takes
  the forces of `load_forces!` for the shifted beads, `force_energy` the sums, and the end
  regrowth (`end_force_weight`) the sum of the slice plus the change that `move_bead!` returns
  for the candidate end, so the candidate costs O(N) pair gradients. The forces of an absent
  bead are zero in the cache, so the shifted bead of an absent bead is the bead itself.
- **Why recompute and not update on acceptance.** An accepted move leaves its slices stale and
  the next move that reads one recomputes it, N² pair gradients. Updating the cache from the
  proposal's forces would make every accepted move write the cache and let the rounding of
  successive updates drift from the positions, which is the defect 0066 avoided. The cost is
  paid per accepted move, not per proposal.

## Not adopted

- **A commit of the proposal's forces.** It would remove the N² recomputation of an accepted
  move, at the price of a trial layer in every move, the exchange of columns by `Permute`,
  `Swap` and the splices of the grand-canonical worm, and a tolerance in `check_invariants`.
  The next step if the recomputation dominates: #145.
- **A cache of the pair gradients (dim × N × N × M)** of 0066: it still stands, for the same
  reasons.
- **Eager recomputation in the mutators.** A move that writes a slice twice (Permute) or a
  whole worldline (insert) would recompute it each time; the stale flag defers the work to the
  one read that needs it.

## Consequences

- 1000 steps of `Displace`, `Reshape` and `Permute` for trapped bosons with
  `HarmonicInteraction` at M = 20 (`Scaling / Particles, HarmonicInteraction, TakahashiImada`),
  main and branch interleaved, minimum of five runs, three repeats: 6.1 ms to 4.8 ms at
  N = 8 (3.1 to 2.5 times the primitive action) and 68 ms to 44 ms at N = 32 (4.2 to 2.7 times).
  The primitive action is unchanged.
- The chain of every workload and every golden file is bit-identical to that of 0066: the
  proposal differs from the old one by rounding only, which would change a decision with a
  probability of the order of 10⁻¹⁰ per step.
- Memory: dim × M × capacity numbers per system under coupled forces, nothing otherwise.
- A new writer of positions or presence has to mark the slices it changes; a missed mark is
  found by `check_invariants` in the test of every move and by the exact finite-M tests.
