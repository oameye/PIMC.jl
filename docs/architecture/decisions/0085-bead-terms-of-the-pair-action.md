# 0085: Evaluate the bead terms of a separable pair action once

Status: accepted

## Context

The primitive approximation gives the link action -τ/2 (V(r) + V(r′)), a function of one
term per end of the link. Two consecutive links of a pair of worldlines share the bead pair
between them, and `pair_action` evaluated the term of each end for every link, so every
bead separation cost two evaluations of V. For bulk helium (N = 64, M = 50, β = 0.5, the
primitive Aziz action cut at L/2) a profile of `measure!` with the worm moves put about 52 %
of the time in the Aziz potential, reached through the pair sums of the window moves and of
the insertion of a worldline. A C++ code that evaluates V once per bead pair is faster here
by about that redundancy (#242).

## Decision

An interaction declares `has_bead_terms(U) = true` together with `bead_term(U, rr)`, the
term of one bead pair at squared separation `rr`, and `bead_pair_action(U, g, g′, τ)` and
`bead_pair_action_derivative(U, g, g′, τ)`, which combine the terms of the two ends of a
link. `pair_action` stays required, because the pair cache, the hard-core checks and the
exact-link readers call it, and an interaction defines it through the three functions so
that the value is the same. The
combine step takes over the floating-point operations that `pair_action` performed on the
two ends, so each link has the same value to the last bit and the chains and the golden
files do not change.

Where the loops use it:

- A window of the moves (`Reshape`, `Permute`, `Swap`, `AdvanceRecede`, and the new
  worldline of an insertion by `OpenClose`) fills a table `work.bead_terms[q, i, slot]` with the term of
  window bead i against the bead of every particle q on its slice (`bead_terms!`), and
  `pair_sum_trial!` reads the two ends of a link from it. The end of link i of particle q is
  the bead of the successor of q on the next slice, which the table holds because every
  particle is listed. One loop serves both kinds of interaction: a compile-time branch on
  `has_bead_terms` chooses between the table and `pair_link`.
- `Displace` carries the term of the end of a link into the start of the next link along
  the worldline, and `ThermodynamicEnergy` does the same for the derivative.

The shipped interaction that declares them is `PrimitivePairInteraction(V; rmax)`, the
primitive approximation of any `AbstractPairPotential` `V`, cut at `rmax`. It is a separate
type, not a keyword of `PairPotentialInteraction`, because the two differ in kind: the
latter prepares into a tabulated exact propagator for one dimension, τ and λ, the former
needs no preparation and has no table; one type with a keyword would hold fields and
branches that only one of the kinds uses. The keyword `rmax` and the name follow
`PairPotentialInteraction`. A potential with a hard core (`core_radius(V) > 0`) is refused with an
`ArgumentError`: its primitive action vetoes only the links whose ends lie in the core and
misses the links that cross it, and the system's core machinery assumes the exact
propagator; `PairPotentialInteraction` is the correct treatment.

`HarmonicInteraction` does not declare bead terms: its term is a single multiplication, so
the table of a window costs more than the geometry it saves, and the window moves on the
shipped harmonic workloads measured 5 to 14 % slower with it. The path is covered by
`PrimitivePairInteraction` in the shared workloads (`helium_primitive_N64_M50`, golden,
inference, allocations, trim).

The interaction must be a primitive pair potential of infinite range: `System` throws an
`ArgumentError` otherwise, because the table lists every particle and a pruned near list
would not hold the successors.

## Not adopted

- **A cache of V on a grid of separations.** It changes the value of the action and so the
  physics of the chain; this change keeps the values bit for bit.
- **Deriving `pair_action` from the bead functions for every interaction that declares
  them.** A generic fallback method on `AbstractInteraction` would hide a missing method
  behind a trait; the interaction states its own `pair_action`.
- **A separate loop for separable interactions.** It would duplicate the logic of the move
  loops, the skips, the sector rules and the `-Inf` handling. The branch is a constant of
  the interaction type.
- **Exact propagators** (tables, contact, hard rods, inverse square) are not separable; they
  evaluate the whole link at once and keep their path.
- **The mutual link of two proposed windows** (`Permute`) and the end regrowth against all
  links evaluate one link each, with no term shared by two links, so they keep `pair_link`.

## Validation

Helium N = 64, M = 50 with the same seed (workload `helium_primitive_N64_M50`) gives the same positions and energy to the last
bit with and without the declaration, for the canonical and the worm moves. No exact
finite-M reference exists for a primitive Aziz action, so the tests compare
`PrimitivePairInteraction` with a hand-written interaction without bead terms bit for bit
under both move sets, and its action with that of `HarmonicInteraction` for a parabolic
potential. The benchmarks are `Sweeps/Moves and observables/helium_primitive_N64_M50` and
three `Moves` entries on the same workload; the numbers are in the pull request.
