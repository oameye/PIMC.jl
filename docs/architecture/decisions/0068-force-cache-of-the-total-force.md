# 0068: A per-slice force cache with O(N) proposal updates and acceptance-time commits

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
known. ADR 0070 extends this cache with the scalar pair-gradient coefficients, so a proposal
computes only the new coefficient for each neighbor.

## Decision

The system owns `ForceCache` (`force_cache`): the force on every present bead of every slice
(dim × M × capacity, zero for an absent bead), the sum of their squares per slice, and a
stale flag per slice. It also owns a separate candidate force and sum for each proposal slice.
The cache is empty without coupled forces.

- **Writers.** A proposal loads cached forces into `work.forces`, updates the candidate bead
  and every other present bead in O(N) pair gradients, and stores the candidate slice. On
  acceptance, after positions, labels and worm state have been written, the move commits those
  staged slices. Rejection discards them without changing the cache. Column exchanges follow
  bead labels through `exchange_tails!`, `relabel_last!`, `splice_worldline!` and
  `excise_worldline!`; wrapped `Permute` proposals remap the staged successor columns.
  `load_forces!` remains the canonical recomputation for a stale slice, including the first
  load.
- **The invariant** is that a non-stale slice holds the forces and sum of its stored
  configuration, within the rounding accumulated by incremental updates. That rounding is a
  multiple of the machine epsilon of the terms that are added and taken away, not of the
  total, which can be small where large pair terms cancel. `check_invariants` compares every
  non-stale slice with a recomputation, each component within 10⁻¹² of the largest sum of the
  magnitudes of the terms of one bead's force on that slice, and the sum within the matching
  bound. It also checks that no proposal is left staged and that the columns of unused
  particle slots are zero. `test/moves/force_cache.jl` runs it after every step of `Permute`
  and of the grand-canonical worm with a pair gradient that depends on the separation, so a
  remap left out is found at the step that made it.
- **The proposal.** `load_forces!` copies the cached forces of a slice into `work.forces`, and
  `move_bead!` puts a bead at a new position, present or absent, updates `work.forces` in O(N)
  pair gradients and returns the change of Σ|F|². The functions `force_change_placed`,
  `_removed`, `_inserted` and `_shifted` apply it bead by bead and stage the resulting slice,
  so that several beads of one slice (Permute, a cycle of Displace) follow one another. The
  change is accumulated as a sum of differences, not as the difference of two sums.
- **One source of the forces.** The estimators read the same cache: `observed_slice` takes
  the forces of `load_forces!` for the shifted beads, `force_energy` the sums, and the end
  regrowth (`end_force_weight`) the sum of the slice plus the change that `move_bead!` returns
  for the candidate end, so the candidate costs O(N) pair gradients. The forces of an absent
  bead are zero in the cache, so the shifted bead of an absent bead is the bead itself.
- **Why commit a proposal rather than update the cache in place.** A separate candidate layer
  keeps rejection transactional. Accepted moves commit only after their stored coordinates,
  particle labels and presence state agree with the candidate; the estimators then read the
  same cache without an N² force rebuild. Incremental updates no longer reproduce the
  position-based sum bit for bit, so the invariant permits the explicit roundoff tolerance
  above. Proposal asymmetries and acceptance formulas are unchanged.

## Not adopted

- **The vector pair gradients (dim × N × N × M)** of 0066: storing the scalar coefficient
  `U′(r)/r` is sufficient because the pair force is radial.
- **Eager recomputation in the mutators.** A move that writes a slice twice or a whole
  worldline would recompute it each time; the proposal layer commits its final candidate once.

## Consequences

- 1000 steps of `Displace`, `Reshape` and `Permute` for trapped bosons with
  `HarmonicInteraction` at M = 20 (`Scaling / Particles, HarmonicInteraction, TakahashiImada`):
  five one-second BenchmarkTools runs, median of their minima, measured 4.092 ms at N = 8 and
  36.055 ms at N = 32 for 1000 steps. Both measurements allocated zero bytes. The earlier
  0068 branch measured 4.8 ms and 44 ms respectively; these timings were not interleaved and
  are indicative, not a controlled ratio. The primitive action is unchanged.
- Proposal random draws and acceptance formulas are unchanged. Incremental cached forces can
  differ in their last bits from a fresh recomputation, so golden chains need not be bit
  identical; recorded references are not re-recorded for this cache optimization.
- Memory: two dim × M × capacity force arrays and two capacity × capacity × M pair-gradient
  arrays per system under coupled forces, plus one capacity × capacity recomputation buffer;
  nothing otherwise.
- A new position or presence mutation must either commit its proposal force slices or mark
  them stale; `check_invariants` checks every committed slice in move tests and exact finite-M
  tests check the transition weights.
