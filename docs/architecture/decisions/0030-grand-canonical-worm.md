# 0030: The grand-canonical worm: a capacity, a mutable particle count, Insert and Remove inside `OpenClose`

Status: accepted. Extends 0014, which left the grand-canonical ensemble open (#17). The refusal of `PairDistance`, `PermutationCycles` and `WindingSuperfluidFraction` is replaced by 0045.

## Context

Insert and Remove change the particle number N during a run. The configuration state was
sized by N at construction (positions, potential cache, pair cache, bounds, permutation and
the scratch buffers) and N was an immutable field of `System`. The G sector carries the
constant C = w (4πλm̄τ)^(-d/2)/(N M m̄), whose sector weight w is tuned by `OpenClose`, and
the acceptance of an insert needs that same C, because the G configurations it creates can
also be reached by opening. The rules of AGENTS.md apply: no `Union` or `nothing` as data,
problem data stays runtime data, model choices are types, one writer per piece of state.

## Decision

- **The ensemble is a model choice, a type.** `System(...; ensemble = Canonical())` or
  `ensemble = GrandCanonical(μ; capacity)`, stored as a fourth type parameter of `System`.
  μ and the capacity are runtime fields of `GrandCanonical`; N stays a runtime value.
- **Storage has a fixed capacity.** Every array is sized for `capacity` worldlines (N in the
  canonical ensemble, so canonical systems are unchanged), and particles 1..N are present.
  The sampled ensemble is the grand-canonical one restricted to N ≤ capacity: an insert into a
  full system is the identity. `ParticleNumber` and its `distribution` show whether a run
  reached the capacity.
- **N lives in a `Ref` held by the immutable `System`** and is read through `nparticles`.
  It is written only by `insert_worldline!` and `remove_worldline!` in `system.jl`, which join
  the writers of 0005. Remove moves the last particle into the freed slot, so the
  present particles stay 1..N; labels carry no weight (docs/derivations.md §12.8).
- **`positions(s)` and `permutation(s)` hold the system**, not its arrays, so their size
  follows N.
- **Insert and Remove are part of `OpenClose`.** In the grand-canonical ensemble it opens or
  inserts in Z and closes or removes in G, each with probability 1/2. The move that owns w
  and m̄ owns every sector change, and the rule of 0014, one sector-changing move per tuple,
  still defines one target. In the canonical ensemble no extra random number is drawn, so
  every canonical chain and its golden files are bit-identical.
- **The G weight is e^{βμn} C(n) for n stored worldlines**, not the thesis's e^{τμ} per
  present link. It leaves `AdvanceRecede`, `Swap`, `Displace` and `Reshape` unchanged.
- **`thermalise!` refuses a grand-canonical system without `OpenClose`**; `measure!` accepts
  any move alone, a component of the mixture, as before.
- **Observables that average per particle of each configuration** (`PairDistance`,
  `PermutationCycles`, `WindingSuperfluidFraction`) throw an `ArgumentError` for a
  grand-canonical system. The energies, `Density`, `WindingNumber` and
  `RotationalSuperfluidFraction` (a ratio of ensemble averages) hold as they are. New:
  `ParticleNumber` and `Compressibility` (κ_T = βV⟨δN²⟩/⟨N⟩²).
- **The G-sector estimators are ensemble averages.** `GreensFunction` is the average over
  P(N) of the canonical Green's functions propagated with H. `CondensateFraction` and
  `OneBodyDensityMatrix` divide by ⟨N⟩, the mean of N over the Z samples, not each sample by
  its own N, so they are ⟨n₀⟩/⟨N⟩ and ⟨∫G⟩/⟨N⟩ (docs/derivations.md §12.8). In the canonical
  ensemble the two definitions coincide.

## Not adopted

- **`System` as a `mutable struct` with `const` fields and a mutable `N`.** Measured: the
  Primitive `Density` observation became 1.10 to 1.25 times slower on three workloads, because
  loads from a mutable object are not hoisted out of the bead loop as those from an immutable
  one are. With the count in a `Ref` the system is immutable again.

- **Growing arrays.** Reallocating when N passes the capacity removes the truncation, but
  every array of `System` and `Workspace` would have to be replaceable, the views returned by
  `positions` would go stale, and a pair cache of N × N × M is copied in full on growth. A
  fixed capacity is exact for its restricted ensemble and the restriction is visible.
- **μ and the capacity as fields of `System` with an enum for the ensemble.** It needs a
  value of μ that means nothing in the canonical ensemble, and a canonical system would carry
  data it ignores. The type states which data exist.
- **μ on the move** (`OpenClose(...; chemical_potential)`). μ is a parameter of the physical
  ensemble like β, and the storage capacity must be known when the system is built, so the
  two would live in two places that must agree.
- **Separate `Insert`/`Remove` or `InsertRemove` moves.** Their acceptance needs w and m̄,
  which `OpenClose` owns and tunes; a second sector-changing move would need a reference to
  the first (shared mutable state between moves) or its own C, and two C define two targets.
- **The thesis's e^{τμ} per present link.** It would add μ to `AdvanceRecede`, which then
  needs the ensemble, and changes nothing in the Z sector.
- **A uniform relabelling on Insert** to make Insert and Remove inverse on labelled states. It
  costs a random number and a slot swap, and the lumped chain (docs/derivations.md §12.8)
  already satisfies detailed balance with the same acceptance.
- **Refusing `CondensateFraction` and `OneBodyDensityMatrix` in the grand-canonical
  ensemble.** Both have a definition as a ratio of ensemble averages that the estimator
  reaches by changing its denominator alone; refusing them would drop the condensate fraction
  where it is most used. Dividing each sample by its own N was not adopted either: it
  estimates Σ P(N) n₀(N)/N, which is not a property of the ensemble.
- **Allowing N = 0 only by construction.** N = 0 is a state of the grand-canonical ensemble;
  `Displace`, `Reshape` and Open treat it as the identity, and an initial N = 0 is allowed.

## Consequences

- The random-draw order of every canonical chain is unchanged; the new workload
  `grand_canonical_N2_M10` has its own golden files.
- Every loop over particles runs over 1..N; buffers of capacity length hold stale entries
  beyond N, so a reduction over a whole buffer is a bug. `normalise_weights!` (Permute, Swap) now
  takes N for this reason.
- Not covered: the superfluid fraction from the winding and the pair and cycle statistics in
  the grand-canonical ensemble, which need averages over the ensemble instead of per
  configuration; the local superfluid density of the periodic box (#40). Insert drew the tail
  uniformly in the box, which is slow for a small trapped cloud in a large box; 0046 draws it
  from the thermal cloud of a harmonic trap.
