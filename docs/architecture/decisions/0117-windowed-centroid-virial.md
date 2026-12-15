# 0117: Windowed centroid virial energy estimator

Status: accepted

## Context

`CentroidVirialEnergy(s)` (ADR 0102) computes the centroid over each full bosonic
permutation cycle of length `L_C = l_C M`. When exchange cycles are long (e.g., superfluid
⁴He or bosons in an optical lattice), the unwrapped cycle deviation `δR_{p,j}` grows with
the cycle length, inflating the variance of `δR · ∇V` for steep pair potentials. Issue #226
asked to measure whether a fixed `W`-slice window along each worldline (following
permutations, as in Janke & Sauer 1997 and DelMaestroGroup/pimc `--virial_window`) beats
both ends (`ThermodynamicEnergy` at `W = 1` and full-cycle `CentroidVirialEnergy`) in
efficiency `1/(σ² t)`.

Cluster measurements on `scc` across four bosonic workloads with exchange (blocked errors
from the same trajectory):

| Workload | Exchange fraction | `Thermodynamic` σ | Full-cycle `CentroidVirial` σ | Best `window = W` σ | Variance reduction vs full CV | Variance reduction vs Therm |
|---|---|---|---|---|---|---|
| Bulk ⁴He `N = 16, M = 50` (`ShiftedForce` Aziz) | 0.48 | 3.60 | 3.46 | 2.25 (`W = 10`) | 2.36x | 2.56x |
| Bulk ⁴He `N = 64, M = 50` (`ShiftedForce` Aziz) | 0.37 | 8.13 | 14.27 | 5.05 (`W = 10`) | 7.98x | 2.59x |
| 2D `OpticalLattice` `N = 16, M = 100` | 0.84 | 0.155 | 0.0482 | 0.0358 (`W = 50`) | 1.81x | 18.8x |
| 2D trap + pair `N = 4, M = 64` | 0.75 | 0.0810 | 0.0199 | 0.0133 (`W = 16`) | 2.22x | 37.0x |

An intermediate window beats both `ThermodynamicEnergy` and full-cycle `CentroidVirialEnergy`
on every tested workload, by up to 8.0x in variance over full-cycle `CentroidVirialEnergy` on
bulk ⁴He `N = 64` (where full-cycle exchange-cycle variance is worse than
`ThermodynamicEnergy`).

## Decision

1. Add keyword `window::Integer = 0` to `CentroidVirialEnergy(s; window = 0)` with an
   `Int` field `window` (no `Union` type). `window = 0` keeps the existing full-cycle
   centroid (default, leaving all existing golden workloads bit-identical); `1 ≤ window ≤ M`
   uses the `W`-slice windowed centroid along worldlines (`docs/derivations.md` §9.1).
2. Implement `centroid_window_kinetic!(e, s, W)` using a single-pass `O(N M)` two-cursor
   sliding window with scalar registers per spatial axis, requiring no additional array
   buffers and zero allocations.
3. Dispatch inside `centroid_cycle_kinetic!(e, s)` when `e.window > 0`, so CPU
   `centroid_virial_energy`, `TakahashiImada` (including coupled pair forces), exact pair
   propagators (`ContactPropagator`, `PairPotentialPropagator`), Ewald interactions,
   `Replicas`, GPU `KernelEx` (1-thread and workgroup-per-chain), and `CheckerboardEx` all
   support `window` through one canonical implementation.

## Considered and not adopted

- **Adding `window` to `VirialEnergy`.** `VirialEnergy` is the global coordinate-scaling
  virial for confining traps (including 1D `LiebLinigerInteraction` and `HardRodInteraction`
  which have no vector `pair_gradient`). Windowed centroid deviations belong to
  `CentroidVirialEnergy`, which already owns the per-bead `delta` buffer and all periodic,
  pair-gradient, and GPU paths.
- **Adding a separate `WindowedCentroidVirialEnergy` type.** Would duplicate struct
  definitions, `batched`/`chain_observable`, `CheckerboardEx` dispatch, and `Adapt` glue for
  one integer parameter.
- **Changing the default `window = 0`.** The optimal `W` depends on the potential stiffness
  and temperature; keeping `window = 0` as default preserves bit-identical behaviour for
  existing callers and golden tests while letting users tune `window` for stiff or strongly
  exchanging systems.

## Consequences

- `CentroidVirialEnergy(s; window = W)` provides a `2x` to `8x` variance reduction over
  full-cycle `CentroidVirialEnergy` on superfluid ⁴He and interacting lattice/trapped bosons
  at the same `O(N M)` sample cost, with zero allocations and full `--trim=safe` and GPU
  compatibility.
