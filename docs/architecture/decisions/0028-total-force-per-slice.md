# 0028: The total force of a pair potential is evaluated per slice and not cached

Status: accepted

## Context

Under the Takahashi-Imada action (0021) a pair potential in the primitive approximation
adds (τ²λ/12) Σ_p |F_p|² to the potential term of every slice, with the total force
F_p = ∇V(x_p) + Σ_{q≠p} ∇U(x_p - x_q) (docs/derivations.md §17). 0021 corrected the external
potential only and refused such an interaction, because a partial correction stays second
order.

The term is a function of a whole slice. The sampler held its action in two forms, one
number per bead (`pot`) and one per pair of links (`pairs`), and both are functions of the
positions they belong to, which `check_invariants` recomputes bit for bit. The square of a
sum over particles is neither. Moving one bead changes the force on every particle of its
slice.

## Options

1. **A cache of the forces**, dim × N × M, updated by every move with the change of the
   pair gradients of the beads it moved. A proposal then costs N pair gradients per changed
   bead. A sum that is updated term by term does not stay equal, bit for bit, to the sum
   recomputed from the positions, so either the invariant check takes a tolerance, or every
   accepted move recomputes the forces of its slices from all pairs. The exchanged tails of
   `Permute` and `Swap` relabel the particles of up to M slices and would need the same.
2. **A cache of the pair gradients**, dim × N × N × M, each a function of two positions like
   `pairs`, with a trial layer, a commit and the exchange of rows in every move. It is exact,
   and it repeats the machinery of the pair cache (0017) for a second quantity in every move.
3. **A cache of the sum per slice**, M numbers. The proposal still evaluates all pairs of
   every slice it changes, and a relabelling changes the order of the sum, so the stored
   number is no longer the recomputed one.
4. **No cache.** A move copies the slice it changes into a buffer, evaluates Σ_p |F_p|²,
   edits the beads it changes and evaluates it again.

## Decision

Option 4.

- An interaction that is a pair potential implements `pair_gradient(U, rr)`, U′(r)/r, and
  declares `has_gradient(U) = true`; both are `public`. `TakahashiImada` accepts an
  interaction that is an exact propagator (`is_exact_propagator`, as before) or has the
  gradient, and `System` refuses the rest at construction.
- Whether the forces are coupled is a property of the action and the interaction types
  (`coupled_forces`), so the branch is resolved at compile time and a system without a pair
  potential runs the code it ran before.
- With coupled forces the bead term `bead_potential` is V alone, and the slices carry the
  squared forces. One kernel, `slice_forces!`, writes the forces of the trial slice
  (`work.trial`, with `work.present` for the beads of an open worm), and `trial_force_sum`
  sums their squares. The value before a move and the value after it come from that one
  function on that one buffer.
- A move states what it does to the slice through three functions, `force_change_placed`
  (beads moved or created), `force_change_removed` (beads removed) and
  `force_change_shifted` (a displaced cycle). There is no state to commit on acceptance and
  nothing for `check_invariants` to compare.
- In the G sector the force term of a slice runs over its present beads. The head and the
  tail are present beads.
- `ThermodynamicEnergy` takes (τ²λ/4) Σ_p |F_p|² per slice, and `Density` and `PairDistance`
  read the beads shifted by (τ²λ/6) F_p. `VirialEnergy` is refused for this combination: it
  needs the Hessian of the total potential energy.

## Not adopted

- Options 1 to 3, for the reasons above. Option 2 is the one to take if the cost below
  becomes the limit: it lowers a proposal from N² to N pair gradients per changed bead.
- A tolerance in `check_invariants` for a cached sum. The exact comparison is the guard that
  found a rounding defect in the pair cache (0017), and a cache that drifts makes the
  acceptance of a move depend on the history of the chain.
- The Chin factorisation, as in 0021.

## Consequences

- With `Primitive`, and with `TakahashiImada` without a pair potential, every chain is
  bit-identical to the one before; the recorded runs are unchanged. Two workloads with the
  total force were added and recorded.
- Cost: 1000 steps of `Displace`, `Reshape` and `Permute` for trapped bosons with
  `HarmonicInteraction` at M = 20 take 2.3 times as long as under the primitive action for
  N = 2, 2.7 for N = 4, 3.1 for N = 8, 3.8 for N = 16 and 4.8 for N = 32 (one run on a
  machine that was not idle). The ratio grows with N, as a slice costs N² and a link N; the
  pair gradient of the harmonic potential is one multiplication, so a costlier pair
  potential shifts the ratio up. `Scaling / Particles, HarmonicInteraction, TakahashiImada`
  tracks it beside the primitive series.
- Tests: exact energies, cycle fractions and the pair distance at the shifted beads for two
  and three particles, with each of the six moves carrying the selection weight in turn
  (`test/scenarios/takahashi_imada_total_force.jl`), and the gap distribution of the worm for
  two particles on a ring against the transfer matrix of the pair
  (`test/moves/worm_total_force.jl`). With the force term removed from one move at a time,
  every removal fails one of the two files.
- A user pair potential needs `pair_gradient` and `has_gradient` to be used with
  `TakahashiImada`.
