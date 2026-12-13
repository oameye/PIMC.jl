# 0104: C1 shifted-force cutoff for PrimitivePairInteraction and bulk He-4 centroid virial

Status: accepted

## Context

In ADR 0102 (`CentroidVirialEnergy`), `PrimitivePairInteraction(V; rmax)` had to be excluded
from virial estimators (`VirialEnergy`, `CentroidVirialEnergy`) and from `TakahashiImada`
because its hard truncation at `rmax` (`V(r)` for `r <= rmax`, `0` beyond) has a step
discontinuity of size `-V(rmax)` at `r = rmax`. Integrating by parts on `exp(-tau U(r))`
introduces a Dirac-delta force impulse `-V(rmax) delta(r - rmax)` that a pointwise derivative
`V'(r)` omits. For bulk 4He with the Aziz HFDHE2 potential (`AzizPotential`) at
`rmax = L/2`, that omitted boundary term biases naive virial estimators by roughly
3.9 K per particle relative to the exact finite-M `ThermodynamicEnergy`.

At the same time, bulk primitive 4He requires large bead counts `M` (small `tau`) for
Trotter convergence, where `ThermodynamicEnergy` suffers from `O(M)` kinetic variance growth.
Unlocking unbiased `CentroidVirialEnergy` for `PrimitivePairInteraction` removes that `O(M)`
variance growth for bulk 4He and any smooth isotropic `AbstractPairPotential`.

## Decision

1. **Add `CutoffMode` scoped enum and C1 shifted-force cutoff to `PrimitivePairInteraction`.**
   - Export `@enumx CutoffMode Hard ShiftedForce`.
   - `PrimitivePairInteraction(V; rmax, cutoff = CutoffMode.Hard)` defaults to
     `CutoffMode.Hard`, leaving all existing calls and recorded golden chains bit-identical.
   - Under `CutoffMode.ShiftedForce`, the pair potential for `r < rmax` is
     `V_sf(r) = V(r) - V(rmax) - (r - rmax) V'(rmax)` and `0` for `r >= rmax`, with
     `V'_sf(r) = V'(r) - V'(rmax)` and `V''_sf(r) = V''(r)` for `r < rmax` (`0` beyond).
     Both `V_sf` and `V'_sf` vanish continuously at `r = rmax`, eliminating the Dirac-delta
     boundary impulse for `Primitive` and keeping the total force `F_p` continuous (`C^0`,
     piecewise `C^1`) for `TakahashiImada`.
   - `V(rmax)` and `V'(rmax)` are precomputed once in the `PrimitivePairInteraction`
     constructor, so the hot path adds no extra potential evaluations.
   - `PrimitivePairInteraction` reports `has_virial`, `has_gradient`, and `has_hessian` as
     `true` only when `cutoff == CutoffMode.ShiftedForce` and the underlying
     `AbstractPairPotential` declares the corresponding derivative trait. Hard-cutoff
     instances continue to be rejected at construction by `CentroidVirialEnergy`,
     `VirialEnergy`, and `TakahashiImada` with an `ArgumentError`.

2. **Extend `AbstractPairPotential` with radial derivatives and implement them for `AzizPotential`.**
   - Declare `public pair_potential_derivative` (`V'(r)`) and
     `public pair_potential_second_derivative` (`V''(r)`), gated by `has_gradient(::AbstractPairPotential)`
     and `has_hessian(::AbstractPairPotential)` (both defaulting to `false`).
   - Implement exact analytic `pair_potential_derivative`, `pair_potential_second_derivative`,
     and a fused internal `pair_potential_and_derivative` for `AzizPotential` so
     `pair_virial` and `CentroidVirialEnergy` compute `V(r)` and `V'(r)` from one evaluation
     of the shared exponential and damping terms.

3. **Add `CellList` acceleration to `CentroidVirialEnergy`.**
   - Use `cells_active(s)` (`mark_within!`) and `apart(s, p, q, 0.0)` in
     `centroid_virial_energy` and `centroid_slice_force_scaling`, matching `virial_energy`,
     `thermodynamic_energy`, and `slice_force_scaling`.

## Considered and not adopted

- **Making `CutoffMode.ShiftedForce` the default.** Changing the default would alter the
  Hamiltonian of existing `PrimitivePairInteraction` runs and invalidate recorded golden
  chains. Keeping `CutoffMode.Hard` as the default preserves exact backward compatibility.
- **Parameterising `PrimitivePairInteraction` on the cutoff mode type.** `has_virial`,
  `has_gradient`, and `has_hessian` are checked only at API boundaries (`System`,
  `VirialEnergy`, `CentroidVirialEnergy`), never inside the Monte Carlo loop. A concrete
  `CutoffMode.T` enum field keeps one concrete `PrimitivePairInteraction{P}` type while
  compiling to a static, branch-predicted check in `bead_term`.
- **Adding a hard-cutoff surface correction term to `CentroidVirialEnergy`.** Estimating
  `-V(rmax) g(rmax)` requires binning the pair distribution at `r = rmax`, introducing
  bin-width bias and extra variance. A C1 shifted-force cutoff makes the virial identity
  exact at finite `M` with zero surface term.

## Consequences

- On 3D bulk 4He (`N = 8`, `n = 0.02198 A^-3`, `beta = 0.5 K^-1`, `rmax = L/2`),
  `CentroidVirialEnergy` agrees with `ThermodynamicEnergy` to within 0.6 standard errors
  across `M = 20, 40, 80` (`-0.54`, `+0.55`, and `-0.20` sigma over 400k steps), eliminating
  the ~3.9 K/particle hard-cutoff bias.
- In `benchmark/estimator_efficiency.jl` (1.0% relative error target, 4 seeds, `N = 8`),
  `CentroidVirialEnergy` reduces steps to target by 2.24x at `M = 40` and 2.91x at `M = 80`,
  delivering 1.53x and 1.96x end-to-end wall-time speedup over `ThermodynamicEnergy`
  (with fused `V, V'` evaluation cutting `CentroidVirialEnergy` step time by ~18% at `M = 80`).
- `PrimitivePairInteraction(AzizPotential(); rmax = 3.5, cutoff = CutoffMode.ShiftedForce)`
  is included in `INTERACTIONS` (`workloads/workloads.jl`), covering it automatically in
  `test/system/interface.jl` (finite-difference verification of `pair_virial`,
  `pair_gradient`, and `pair_hessian`), `test/quality/allocations.jl`, and trim checks.
