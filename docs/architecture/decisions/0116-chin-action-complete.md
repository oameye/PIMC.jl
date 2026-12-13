# 0116: Completing the Chin action (positions, total force, worm moves and efficiency)

Status: accepted

## Context

ADR 0083 introduced the fourth-order Chin action (`Chin(; α = 0.0)`) for canonical moves, exact
pair propagators and energy estimators, deferring four items:

- `#237`: position estimators (`Density`, `PairDistance`, `RotationalSuperfluidFraction`,
  `StructureFactor`, and the local profile of `WindingSuperfluidFraction`).
- `#238`: pair potentials in the primitive approximation (`HarmonicInteraction`) via the total
  force on alternating slices.
- `#236`: worm moves (`OpenClose`, `AdvanceRecede`, `Swap`), the `GrandCanonical` ensemble and
  G-sector estimators (`GreensFunction`, `OneBodyDensityMatrix`, `CondensateFraction`,
  `RegionDensityMatrix`, `Compressibility`).
- `#239`: efficiency comparison at equal Trotter accuracy against `TakahashiImada` and
  `Primitive`, and choice of the default `α`.

## Decision

- **Position estimators (`#237`).** From the source derivative of `U_j` (docs/derivations.md §23),
  slice `j` carries weight `c_j` (2/3 on odd slices, 4/3 on even) and shifted bead position
  `x̃_{j,p} = x_{j,p} + (2 d_j / c_j) τ²λ F_{j,p}`, wrapped into the box. `observed_slice`
  implements this shift and `slice_position_weight` supplies `c_j` (1 for `Primitive` and
  `TakahashiImada`, leaving their chains and estimators bit-identical). `RotationalSuperfluidFraction`
  keeps the exact finite-M moment of inertia `I` of §15 and evaluates `I_cl` on the weighted
  shifted beads so that both `I` and `I_cl` are fourth order.
- **Primitive pair potentials (`#238`).** `coupled_forces(::Chin, U)` is `!is_exact_propagator(U)`.
  On slice `j`, beads carry `c_j V`, links carry `-τ/2 (c_j U(r) + c_{j+1} U(r′))` via
  `slice_pair_action` (reusing `pair_action(U, rr, rr, 0, τ, λ) = -τ U(r)` without extending
  `AbstractInteraction`), and slices carry `-d_j τ³λ Σ_p |F_p|²` through the existing `ForceCache`
  with slice-dependent `force_weight(s, j)`. `force_energy` and `force_virial` weight each slice
  by `3 d_j` and `d_j`, and `pair_virial` is weighted by `c_j`.
- **Worm moves and G-sector estimators (`#236`).** All refusals in `check_action` and
  `check_action_moves` (deleted) are lifted. Every present bead in the G sector carries its own
  slice weight `exp(-τ U_j)` and every slice carries its force weight `d_j τ³λ`. Because `M` is
  even, the parity of every chain position `j + i - 1` matches `mod1(j + i - 1, M)`, so every
  worm and grand-canonical move satisfies detailed balance as written. Averaging over all `M`
  head slices gives `G_M = ½ (G_M^{odd} + G_M^{even})`, which is symmetric in `(x, y)` for every
  gap `g`. End regrowth uses `bead_potential(s, x, k)`, `pair_link(..., j)`, and `force_weight(s, j)`.
- **Default `α` and efficiency (`#239`).** Keep the default `α = 0.0`. At `α = 0.0`, `d_1 = 0` on
  odd slices, avoiding the gradient term on half the slices and giving the smallest position bias
  at coarse `M`.

## Efficiency measurements (`#239`)

Wall time to target statistical error `T_tgt = S_tgt * t_step` at equal Trotter bias, measured on
2D `HarmonicTrap(1.0)`, `N = 2` bosons, `β = 4.0` (400,000 steps after 30,000 thermalisation
steps, `canonical_moves`):

### Diagonal energy (`ThermodynamicEnergy`, target bias <= 2e-3, target σ = 2e-3)

| Action | M | Bias | σ(E) | ns/step | steps_tgt | T_tgt (ms) |
|---|---:|---:|---:|---:|---:|---:|
| `Primitive` | 46 | 1.87e-3 | 0.01711 | 444.5 | 29,265,285 | 13,007.8 |
| `TakahashiImada` | 8 | 8.27e-4 | 0.00579 | 206.6 | 3,348,231 | 691.8 |
| `Chin(α = 0.0)` | 10 | 9.02e-4 | 0.00665 | 231.8 | 4,417,829 | 1,024.2 |
| `Chin(α = 0.3)` | 8 | 8.68e-4 | 0.00621 | 207.7 | 3,850,649 | 799.9 |
| `Chin(α = 0.5)` | 10 | 1.23e-3 | 0.00907 | 221.6 | 8,232,744 | 1,824.5 |
| `Chin(α = 1.0)` | 12 | 1.63e-3 | 0.00727 | 266.9 | 5,278,433 | 1,409.0 |

### Pair distance (`PairDistance`, target bias <= 2e-3, target σ = 5e-3)

| Action | M | Bias | σ(r²) | ns/step | steps_tgt | T_tgt (ms) |
|---|---:|---:|---:|---:|---:|---:|
| `Primitive` | 46 | 1.88e-3 | 0.01071 | 499.2 | 1,834,942 | 916.1 |
| `TakahashiImada` | 4 | 4.95e-4 | 0.01031 | 173.4 | 1,700,801 | 295.0 |
| `Chin(α = 0.0)` | 4 | 2.85e-4 | 0.01105 | 174.8 | 1,954,408 | 341.7 |
| `Chin(α = 0.3)` | 10 | 1.01e-3 | 0.01062 | 235.4 | 1,803,855 | 424.6 |
| `Chin(α = 0.5)` | 10 | 1.92e-3 | 0.01105 | 232.4 | 1,955,140 | 454.4 |
| `Chin(α = 1.0)` | 14 | 1.40e-3 | 0.01141 | 297.5 | 2,081,231 | 619.1 |

### Off-diagonal `GreensFunction` (`G(0, β/2)`, 2D ring trap `L = 3.0`, `β = 3.0`, `N = 2`)

Under the current G-sector convention of §12.7 (head and tail carry full bead weights `exp(-τ U_j)`
rather than symmetric half-weights `exp(-τ U_1 / 2)` on odd ends), the end-weight bias is O(τ)
for both `Primitive` and `Chin`:

- `Primitive`: diff from `M = 128` is `-1.07` (`M = 8`), `-0.527` (`M = 16`), `-0.232` (`M = 32`).
- `Chin(α = 0.0)`: diff from `M = 128` is `-1.02` (`M = 8`), `-0.513` (`M = 16`), `-0.228` (`M = 32`).

At fixed `M = 12` (target σ = 2e-3), `Primitive` takes `99.5 s` (`237.4 ns/step`), `Chin(α = 0.0)`
takes `151.6 s` (`270.1 ns/step`), and `TakahashiImada` takes `183.1 s` (`261.9 ns/step`).

### Summary

- For diagonal energy and position observables, both `TakahashiImada` and `Chin(α = 0.0)` are
  12x to 19x faster than `Primitive` on energy and 2.7x to 3.1x faster on `PairDistance`.
  `TakahashiImada` remains slightly faster than `Chin(α = 0.0)` (1.16x to 1.48x) on purely
  diagonal observables because its uniform slices have slightly lower variance.
- For off-diagonal `GreensFunction` under the full-end-weight convention of §12.7, the O(τ) end
  bias dominates the O(τ⁴) interior propagation error of `Chin`, so `Primitive` remains faster
  until a symmetric-end / odd-slice-reweighted off-diagonal estimator is adopted.

## Not adopted

- **Restricting worm ends to odd slices with half-weight reweighting.** This would remove the
  O(τ) end-weight bias in `GreensFunction` for `Chin`, but changes the G-sector convention of
  §12.7 shared with `Primitive` and `TakahashiImada`. Keeping the uniform convention first lets
  all worm moves and G-sector estimators be verified against exact finite-M references; a
  symmetric-end off-diagonal estimator can be layered on top later if needed.
- **Adding a slice-weighted `pair_action` method to `AbstractInteraction`.** Reusing
  `pair_action(U, rr, rr, 0, τ, λ) = -τ U(r)` keeps the public extension interface unchanged.
