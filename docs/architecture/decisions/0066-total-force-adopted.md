# 0066: Takahashi-Imada takes the total force of a pair potential, evaluated per slice

Status: accepted; supersedes ADR 0050; the per-slice cache of the forces of 0068 refines it, and 0069 defines the virial estimator that it refuses

## Context

Under the Takahashi-Imada action (0021) a pair potential in the primitive approximation adds
(τ²λ/12) Σ_p |F_p|² to the potential term of every slice, with the total force
F_p = ∇V(x_p) + Σ_{q≠p} ∇U(x_p - x_q) (docs/derivations.md §17). Without it the action
stays second order (the two "pair primitive" lines of the table in §17), so 0021 refused the
combination. Issue #36 asked for it, and PR #100 implemented it for the canonical sector and
the canonical worm. ADR 0050 recorded the decision not to merge it, on a measurement of the
time to a target energy error against the primitive action with the better estimator:

- the cost per step is 2.3 to 4.8 times that of the primitive action for N = 2 to 32;
- the gain is 4 to 6 for few particles in a smooth pair potential, 1.3 to 2.3 at N = 16, and
  falls with N because a slice costs N² pair gradients where a link costs N pair actions;
- on a stiff short-range repulsion (a Gaussian core, g/a² = 320) the gain is 1.5 at a 1 %
  target and below one at 0.3 % and 0.1 %, because the primitive action with `VirialEnergy`
  pays no variance for its larger M while Takahashi-Imada has the thermodynamic estimator
  only;
- the force term would also be needed by Insert and Remove of the grand-canonical worm,
  which 0050 did not yet have to carry.

The decision to adopt it is the maintainer's: a user pair potential in the primitive
approximation, with the fourth-order action, is a use case the package should have
(quasi-exact finite-M references exist for it, and the cost is paid only by systems that
ask for it), on the condition that it costs every other system nothing.

## Decision

`TakahashiImada` accepts a pair potential that implements `pair_gradient(U, rr)`, U′(r)/r,
and declares `has_gradient(U) = true`; both are `public`. The constructor still refuses an
interaction that is neither an exact propagator nor has the gradient. The design is that of
#100, ported onto the interaction layer, the G-sector supertype and the grand-canonical worm
of main.

- **Resolved from the types.** `coupled_forces(action, interaction)` is true for
  `TakahashiImada` with an interaction that is not an exact propagator, and false for every
  other pair. A branch on it folds at compile time, so `Primitive`, and `TakahashiImada`
  without a pair potential or with an exact propagator, run the code they ran before.
- **One kernel per slice.** With coupled forces `bead_potential` is V alone and the slice
  carries exp(-τ (τ²λ/12) Σ_p |F_p|²) over its present beads. `slice_forces!` writes the
  forces of the trial slice (`work.trial`, `work.present`, for the beads of an open worm and
  the label N + 1 of an inserted particle), `trial_force_sum` sums their squares, and a move
  states what it does to the slice through `force_change_placed`, `force_change_removed`,
  `force_change_inserted` and `force_change_shifted`. The value before and the value after
  come from that one function on that one buffer. There is no state to commit, nothing for
  `check_invariants` to compare, and no cache.
- **Every move.** `Displace`, `Reshape`, `Permute`, `OpenClose` (open, close, and in the
  grand-canonical ensemble Insert and Remove), `AdvanceRecede` (the head and the tail steps,
  and the whole-worldline advance and recede) and `Swap` carry the factor. Insert and the
  whole-worldline advance add the bead of particle N + 1 to the slices; Remove and the
  whole-worldline recede delete the beads of their worldline.
- **Estimators.** `ThermodynamicEnergy` takes (τ²λ/4) Σ_p |F_p|² per slice, `Density` and
  `PairDistance` read the beads at x_p + (τ²λ/6) F_p, and the end regrowth of
  `GreensFunction` and `OneBodyDensityMatrix` weighs a candidate end with the force term of
  its slice. `VirialEnergy` is refused for this combination: it needs the Hessian of the
  total potential energy.
- **Evidence of no regression on existing paths.** The recorded runs of every existing
  workload are bit-identical to those of main; the only new golden files are those of three
  new workloads (canonical, canonical worm and grand canonical, with the harmonic pair under
  Takahashi-Imada). The inference and allocation gates pass on the new workloads and on nine
  existing ones that run the changed moves. Time per step of the benchmarks of the Moves,
  Sweeps, Observables and Scaling groups (62 existing ones), main and branch interleaved,
  4 runs on a shared machine: the median ratio of every benchmark lies in 0.97 to 1.05
  except single-run spikes of nanosecond observables that the change does not touch
  (the observed range of a ratio across runs, up to 1.4, comes from one run of the branch).
  The full comparison is the benchmark job of the PR.

## Not adopted

- **A cache of the pair gradients (dim × N × N × M).** It lowers a proposal from N² to N pair
  gradients per changed bead and is the step to take if the cost below becomes the limit. It
  repeats the machinery of the pair cache (0017) in every move, with a trial layer, a commit
  and the exchange of rows by `Permute`, `Swap` and the splices of the grand-canonical
  worm. Measured and rejected in 0070.
- **A cache of the forces or of the sum per slice.** A sum that is updated term by term does
  not stay equal, bit for bit, to the sum recomputed from the positions, so either
  `check_invariants` takes a tolerance, or every accepted move recomputes the sums of its
  slices from all pairs. A tolerance would hide the rounding defects that the exact
  comparison found in the pair cache (0017).
- **A virial estimator for the total force.** It needs `pair_hessian` in the interaction
  interface and N² pair Hessians per sample. ADR 0050 found that the thermodynamic estimator
  is why the gain is smallest on a stiff core, where the variance of `ThermodynamicEnergy`
  grows with M. Follow-up in #145.
- **Refusing the grand-canonical ensemble.** Insert, Remove and the whole-worldline steps
  carry the force term, tested against exact finite-M results.
- **The Chin action**, as in 0021.

## Consequences

- The gain that 0050 measured is unchanged: 4 to 6 times fewer beads for few particles in
  a smooth pair potential, falling with N and with the stiffness of the core. A user who wants
  a stiff short-range repulsion takes an exact pair propagator (0026, 0057), whose pair term
  needs no correction. A tabulated pair-product action for a smooth potential is the route for
  helium-like systems.
- Cost: 1000 steps of `Displace`, `Reshape` and `Permute` for trapped bosons with
  `HarmonicInteraction` at M = 20 take 3.1 times as long as under the primitive action at N = 8
  and 3.2 at N = 32 (ADR 0050 measured 2.3 to 4.8 for N = 2 to 32). A slice costs N² pair gradients and the harmonic one is a multiplication, so a
  costlier pair potential raises the ratio. `Scaling / Particles, HarmonicInteraction,
  TakahashiImada` tracks it beside the primitive series.
- Tests: the exact energy, cycle fractions and pair distance for two and three bosons with each
  of the six canonical and worm moves carrying the selection weight in turn
  (`test/scenarios/takahashi_imada_total_force.jl`); the gap distribution of the worm for two
  particles on a ring against the transfer matrix of the pair (`test/moves/worm_total_force.jl`);
  the distribution of N and the energy of up to three bosons in the grand-canonical
  ensemble, with Insert and Remove and with the whole-worldline steps dominating
  (`test/moves/grand_canonical_total_force.jl`); and the end regrowth against the stored
  ends (`test/observables/worm_estimators_total_force.jl`, on a ring where worms of gap one are common). The force term was removed at one call site at
  a time and these files rerun. Detected: `Reshape`, `Permute`, opening and closing a worm,
  Insert, Remove, the whole-worldline advance and recede, and `Swap` (15 standard errors in the
  energy at τ = 2). The end regrowth is tested by the weight of the head: on the wrong slice
  it fails at 9 standard errors, on the right one the largest pull is 2.2. The force term removed from `Displace`: the
  energy of three distinguishable particles is 59 standard errors off. Removed from the head
  advance and from the tail advance of `AdvanceRecede`: 7.1 and 7.9 standard errors. Removed from
  the head recede or the tail recede: not detected (0.0 standard errors, the chain is unchanged), because with a repulsive pair potential
  and a trap every recede step of the sampled states is accepted, whatever its force term is.
  With an attractive pair potential (κ = -0.3, three bosons, τ = 8) the weight of a removal falls
  below one for some beads, and the energy is 9.6 (head) and 10.3 (tail) standard errors off
  without the term; the last test of `test/scenarios/takahashi_imada_total_force.jl` carries it.
- A user pair potential needs `pair_gradient` and `has_gradient` to be used with
  `TakahashiImada`.
