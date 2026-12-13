# 0089: Non-reversible parallel tempering with a deterministic even-odd schedule

Status: accepted

## Context

Slow modes such as density transitions in the grand-canonical ensemble, deep optical lattices,
or low-temperature exchange cycles can trap a single Monte Carlo chain in one basin. Parallel
tempering couples a ladder of K replicas spanning a parameter (chemical potential μ, inverse
temperature β, trap stiffness, or interaction coupling) so configurations can travel to an
easier regime, mix, and return (#144 item 5).

Reversible parallel tempering (proposing random adjacent pairs) moves configurations
diffusively across the ladder in O(K²) swap rounds. Non-reversible parallel tempering (NRPT)
with the deterministic even-odd (DEO) schedule (Syed et al., J. R. Stat. Soc. B 84, 321 (2022),
arXiv:1905.02939) alternates between disjoint odd pairs `(1,2), (3,4), ...` and even pairs
`(2,3), (4,5), ...`, lifting the chain with a binary parity bit to achieve O(K) ballistic
round-trip scaling while preserving the exact product target distribution.

## Decision

**`Tempering{S, M}` owns a ladder of K >= 2 distinct systems and their move tuples.** All
replicas share the concrete system type `S <: System` and move tuple type `M <: Tuple`, along
with runtime-checked spatial dimension, bead count `M`, box side `L`, kinetic scale `λ`, and
stored particle capacity. Parameter ladders (varying μ, β, potential parameters, or
interaction couplings) stay runtime data inside one concrete `S`, matching the design rule
that problem data stays data.

**Deterministic even-odd swaps with a dedicated generator.** `Tempering` holds its own
`Xoshiro` generator (seeded deterministically from the replica seeds by SplitMix64 mixing, or
from an explicit `seed` keyword) and a parity flag `even::Bool`. Each `swap_every` local
steps, local exploration runs across all K replicas through an `AbstractExecutor`
(`SerialEx()` or `ThreadedEx()`), and then `swap_round!` proposes swaps sequentially in
index order on the active disjoint pairs using `t.rng`. Because no swap depends on thread
scheduling and each replica uses only its own generator during local sweeps, `SerialEx()` and
`ThreadedEx()` produce bit-identical results at any thread count.

**Exact swap acceptance across both sectors and all actions.** `log_weight_difference`
evaluates the exact log ratio `ln[π_a(X_b) π_b(X_a) / (π_a(X_a) π_b(X_b))]`, including:

- chemical potential `(β_a μ_a - β_b μ_b)(N_b - N_a)`,
- G-sector support (`gap <= largest_gap`) and sector-weight constant `log_sector_constant`
  when either replica has an open worm,
- free propagator normalisation `-(d/2)(L_b - L_a) ln(τ_a / τ_b)` when both `τ` and the
  present link count differ,
- kinetic link action, external potential (including uncoupled `TakahashiImada`), pair action
  (rejecting `-Inf` hard-core overlaps), and coupled `TakahashiImada` total forces.

When adjacent replicas share `β`, `potential` and `interaction` (such as a μ-only ladder),
all configuration-dependent action terms cancel identically in O(1) time and accepted swaps
exchange the cached `pot`, `radius`, `pairs` and `force_cache` arrays in place without
recomputation. Otherwise the receiving systems refresh their caches so `check_invariants`
holds after every swap.

**Per-replica observables in `measure!`.** Unlike `Replicas`, where every replica samples the
same distribution and pools into one observable tuple, each replica of a `Tempering` ladder
samples a different distribution. `measure!(t, observables; steps, swap_every, every, executor)`
therefore takes a vector of `K` observable tuples or named tuples, one per replica.

**Round-trip tracking.** `Tempering` tracks walker direction labels (`Up`, `Down`,
`Unlabelled`) alongside the configurations and counts completed `1 -> K -> 1` traversals via
`round_trips(t)`, alongside per-pair acceptance rates via `swap_rates(t)`.

## Not adopted

- **Restricting swaps to `Sector.Z` only.** In grand-canonical worm runs each replica spends
  roughly half its time in `Sector.G`, so rejecting whenever either replica is open would
  discard about 75 % of swap proposals. Including the exact G-sector constant `C_k(N)` and
  updating `worm.limit` allows exact swaps in and between both sectors.
- **Reversible random-pair parallel tempering.** Diffusive O(K²) round-trip scaling is
  strictly dominated by the DEO schedule at the same per-round cost.
- **Heterogeneous replica types (e.g. `Vector{System}`).** Abstract element types would box
  every hot-path call and break inference and trimming. All parameter ladders of one model
  already share a concrete `System` type.
- **Mutating `System` references to swap pointers.** `System` is immutable and owns its
  buffers; swapping array contents in place keeps `t[i]` pointing to the same `System` object
  that the caller constructed and built observables for.

## Consequences

- `Tempering`, `swap_rates`, and `round_trips` are exported, with `thermalise!` and `measure!`
  methods taking `t::Tempering` and an executor (`SerialEx` or `ThreadedEx`).
- `t[i]`, `length(t)`, and `eachindex(t)` provide public access to the replica systems without
  exposing struct fields.
- Derivations live in `docs/derivations.md` §21, and stationarity against exact finite-M
  references is tested in `test/system/tempering.jl`.
