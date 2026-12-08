# 0067: The trim check covers the types of a system pairwise

Status: accepted

## Context

The check "Public API under --trim=safe" (`make trim`, TrimTrace recording
`test/trim/public_calls.jl` and compiling the recorded signatures) took 2 to 3 minutes on main
on 12-03 and 15 to 18 minutes by 12-06. The steps were the grand-canonical loop (ADR for #108),
the matrix-squared pair tables (#140, 6 to 12 minutes) and the sector readers (#157, 13 to 18
minutes). One pull request ran for 59 minutes until the runner died. Recording alone took about
8 minutes locally and wrote a 3.9 MB `entry.jl`.

The cause was the product of 3 potentials, 14 `INTERACTIONS` entries, 2 actions and 2 default
move sets, up to 168 canonical systems, plus up to 84 grand-canonical ones, each exercised with
about 35 observable builders. `System` is specialised on its potential, interaction, action and
ensemble, so each system was a separate compile, and the helium and hard-core tables were
rebuilt by matrix squaring for every system.

Most of that product repeats signatures. The prepared interaction is the type a system holds,
and it carries dimension, coupling, core radius and table as values: the 14 entries prepare
into 7 types (`PairPotentialPropagator` is both helium and the hard core, in every dimension;
`InverseSquarePropagator` and `ContactPropagator` likewise). Keywords such as `nbins` are
values of one signature.

## Decision

- The systems of the trim check are a pairwise cover of four factors: potential, prepared
  interaction (one per type), action, and mode (canonical with `canonical_moves`, canonical
  with `worm_moves`, grand-canonical with `worm_moves`). Every pair of values of two different
  factors occurs in a built system. Where one factor's code is called with another's types, as
  the total force of `TakahashiImada` on a pair interaction or a worm move on a pair table, the
  two factors meet. A greedy cover (`test/trim/pairwise_cover.jl`) chooses the systems and
  skips a combination that `System` refuses with an `ArgumentError`, leaving its pairs to
  others, so a combination that becomes accepted (as `TakahashiImada` with `HarmonicInteraction`
  did with ADR 0066) is covered without editing the file.
- `INTERACTIONS` stays the one list a new interaction enters. The trim check prepares the first
  entry of each type once, at the time step and kinetic scale of the cover, and reuses the
  prepared value for the cover and for the extension-interface calls.
- Plain observable builders run on every system of the cover; the keyword and argument shapes
  run on one canonical and one grand-canonical system. The shared workloads still run in full.
- Systems run 500 steps: recording sees the same calls as a long run.

Result: 21 systems (252 at most before), 21 distinct system and move types (126 at most
before), 2 table builds (about 40 before), 14 observable builders per system (about 35 before).

Considered and not adopted:

- **The full product of interaction, action and mode (42 systems).** It covers triples, but a
  call unresolved for a triple and for no pair requires a function that dispatches on all three
  at once; the factors enter through separate methods. Twice the compile for no known case.
- **The full product with the potential rotated.** Same cost as above, the potential still not
  paired with everything by construction.
- **Hand-listed systems.** A new interaction or action would need an edit of the trim file,
  against AGENTS.md (a feature enters through the shared workloads).
- **Dropping the potential factor.** `TakahashiImada` reads the gradient of the potential and
  the lattice, trap and free potential differ in `bead_potential` types.

## Consequences

- Dropped coverage: triples of types not in a workload. A failure that appears only for one
  potential, interaction, action and mode together is found by the workloads or not at all.
  The grand-canonical total force on a pair potential is a workload.
- A new potential, interaction or action raises the cover by about the size of the largest
  factor, not by a factor.
- The check lists the types it covers through `INTERACTIONS`, `potentials`, `actions` and
  `modes` in `test/trim/public_calls.jl`; a new ensemble or default move set enters `modes`.
