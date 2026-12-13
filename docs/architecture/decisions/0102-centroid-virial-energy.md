# 0102: Centroid virial energy estimator and end-to-end efficiency benchmark

Status: accepted

## Context

An audit of the energy estimators in `src/observables.jl` showed two distinct energy
estimators:

1. `ThermodynamicEnergy`: universal across all actions, potentials, interactions and boundary
   conditions, but its kinetic term `dN/(2 tau) - sum |Delta|^2 / (4 lambda tau^2 M)` has
   variance growing as `O(M)`.
2. `VirialEnergy`: coordinate virial `V + x . grad V / 2 + ...`, which removes the `O(M)`
   kinetic variance but relies on vanishing density at the box faces (`is_confining(V)` and
   `L/2 >= 6 * cloud_size`). As a result it cannot be used for periodic systems
   (`NoPotential`, `OpticalLattice`), including the shipped `lattice_N16_M100` and
   `takahashi_lattice_N16_M25` workloads.

The audit also examined pair interactions without `has_virial`:
- `PrimitivePairInteraction(V; rmax)` (such as bulk primitive Aziz He-4) truncates `V(r)`
  with a hard step at `rmax`. Differentiating the truncated potential omits the Dirac-delta
  impulse `-V(rmax) delta(r - rmax)` at the cutoff, which introduces a large bias (~3.9 K
  per particle for Aziz He-4 at `rmax = L/2 = 7.14 A`). It therefore stays excluded from
  virial estimators unless a smooth, unshifted or shifted-force potential is used.
- `ContactPropagator` and `PairPotentialPropagator` store tabulated `u` and `d_tau u` only,
  without exact spatial derivatives `grad_r u`, `grad_{r'} u`. Per ADR 0073, finite
  differencing the table is not adopted.

Meanwhile, all three built-in external potentials (`NoPotential`, `HarmonicTrap`,
`OpticalLattice`) already implement `potential_and_gradient!` (`has_gradient = true`) and
`hessian!` (`has_hessian = true`), and `HarmonicInteraction` implements `pair_gradient` and
`pair_hessian`.

## Decision

1. Add `CentroidVirialEnergy(s)` as an exported Z-sector energy estimator implementing the
   Brownian-bridge centroid virial with full support for bosonic permutations, periodic
   winding, `Primitive` and `TakahashiImada` actions (including coupled pair forces), and
   both `Canonical` and `GrandCanonical` ensembles (`docs/derivations.md` §9.1).
   - `CentroidVirialEnergy` owns preallocated, concrete-typed buffers (`visited`, `delta`,
     `pos`, `mean_u`) so `observe!` is allocation-free and trim-safe.
   - `check_observable` requires `L >= 8 sqrt(2 lambda tau)` (so single-link periodic images
     have negligible weight), `has_gradient(V)`, `!interacting(U) || has_gradient(U)`, and
     `check_virial(action, V, U)` for `TakahashiImada` Hessians.
   - `VirialEnergy` is kept untouched: it remains the right estimator for trapped exact pair
     propagators (`LiebLinigerInteraction`, `HardRodInteraction`, `InverseSquarePropagator`)
     whose scale virial `pair_action_virial` is known analytically without full vector
     gradients.
2. Add `Observables / CentroidVirialEnergy / <workload>` diagnostic entries to
   `benchmark/observables.jl` (strictly 3-level `category/scenario/parameter`) and a
   standalone end-to-end efficiency benchmark script `benchmark/estimator_efficiency.jl`
   measuring variance reduction and wall time to target relative statistical error
   (`steps_to_target * time_per_step`) across `M` and physics targets.

## Considered and not adopted

- **Replacing `VirialEnergy` with `CentroidVirialEnergy`.** `VirialEnergy` supports exact
  pair propagators (`LiebLinigerInteraction`, `HardRodInteraction`,
  `InverseSquarePropagator`) via 1-parameter scale derivatives `pair_action_virial`, whereas
  `CentroidVirialEnergy` requires vector gradients (`pair_gradient`). The two estimators
  have complementary domains.
- **Adding `pair_gradient` / `pair_virial` to `PrimitivePairInteraction` with a hard cutoff.**
  The step discontinuity at `rmax` biases any naive virial estimator against the exact
  finite-M `ThermodynamicEnergy` of the truncated potential.
- **Allocating temporary buffers inside `centroid_virial_energy`.** Would violate the
  zero-allocation hot-path rule and hurt throughput.

## Consequences

- Periodic systems (`OpticalLattice`, `NoPotential`) gain an `O(1)`-variance energy estimator
  at large `M`, achieving 2.4x to 5.1x end-to-end wall-time speedup on 2D `OpticalLattice`
  (`M = 25..100`) and 12.8x to 33.4x speedup on 2D periodic free bosons (`M = 16..64`).
- On trapped interacting bosons (`HarmonicTrap` + `HarmonicInteraction`),
  `CentroidVirialEnergy` also outperforms `VirialEnergy` (3.2x vs 2.2x speedup over
  `ThermodynamicEnergy` at `M = 64`) because the classical centroid mode is integrated out
  analytically.
- `CentroidVirialEnergy` is covered by the shared workloads (`workloads/workloads.jl`),
  quality gates (`concrete_types`, `aqua`, `inference`, `explicit_imports`, `allocations`),
  and trim check (`test/trim/public_calls.jl`).
