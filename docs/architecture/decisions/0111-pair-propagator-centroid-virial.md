# 0111: Spatial gradients and CentroidVirialEnergy for exact pair-product propagators

Status: accepted

## Context

Exact pair-product propagators (`ContactPropagator` for 2D contact bosons and
`PairPotentialPropagator` for 1D/2D/3D matrix-squared potentials such as 3D 4He `AzizPotential`
and `HardCorePotential`) reduce the required bead count `M` by 5x to 10x compared to the
primitive approximation (`PrimitivePairInteraction`). However, until now both propagators
lacked spatial gradients of the link action `u(r, r'; tau)` and were rejected by
`CentroidVirialEnergy` and `VirialEnergy`. Users running exact pair-product actions were
forced back onto `ThermodynamicEnergy`, whose kinetic variance grows as `O(M)`.

Unlocking `CentroidVirialEnergy` (and `VirialEnergy`) for `ContactPropagator` and
`PairPotentialPropagator` combines the 5x to 10x smaller bead count of exact pair-product
actions with `M`-independent energy variance, without changing the propagator struct layouts
or breaking GPU `KernelEx` compatibility.

## Decision

1. **Add a rotation-invariant pair-action gradient extension interface.**
   - Declare `public pair_action_gradients` and `public has_pair_action_gradients` (default
     `false`) in `PIMC`.
   - For a relative link `(r, r')` with squared lengths `rr = |r|^2`, `rr' = |r'|^2`, and
     `dd = |r - r'|^2`, `pair_action_gradients(U, rr, rr', dd, tau, lambda)` returns three
     scalars `(A, B, C)` such that
     `grad_r u = A r + C r'` and `grad_{r'} u = B r' + C r`.
   - This scalar decomposition is dimension-generic, zero-allocation, and works identically in
     CPU loops and GPU `KernelEx` workgroup kernels.
   - An internal fused helper `pair_action_derivative_and_gradients(U, rr, rr', dd, tau, lambda)`
     evaluates `du/dtau` and `(A, B, C)` from a single table cell/stencil lookup per link.
   - `ScaledInteraction` forwards `has_pair_action_gradients`, `pair_action_gradients`, and
     `pair_action_derivative_and_gradients` by scaling `(A, B, C)` with `S.scale`.

2. **Compute exact analytical interpolant gradients for `ContactPropagator` and `PairPotentialPropagator`.**
   - **`ContactPropagator` (2D):** Differentiate the bilinear interpolant of `R(r, r')`
     analytically in `r` and `r'` (and `E = exp(-((r + r')^2 - dd)/(4 sigma))` in `r`, `r'`,
     and `dd`). Because bilinear interpolation is `C^0` continuous and piecewise smooth, the
     analytical derivative matches the sampled `pair_action` with zero cell-boundary impulse
     and requires no additional tables.
   - **`PairPotentialPropagator` (1D, 2D, 3D):** Differentiate the 4-point cubic Lagrange
     interpolant (`cubic_stencil_and_derivative`) in `r`, `r'`, and `eta = sin(theta/2)`, plus
     the hard-core wall factor `ln(1 - exp(-x))` via `exp(-x) / (-expm1(-x))` when `a > 0`.
     Because cubic Lagrange interpolation is `C^0` continuous and piecewise `C^inf`, cell
     boundaries carry zero impulse. Under uniform scaling (`VirialEnergy`), `eta` is
     scale-invariant so `pair_action_virial` reduces to `-du/dtau - (r du/dr + r' du/dr') / (2 tau)`.
   - Neither struct adds new fields, preserving `Adapt.@adapt_structure` GPU compatibility and
     zero extra device memory.

3. **Enforce outer boundary continuity at `rmax` and extend `CutoffMode.ShiftedForce` to `PairPotentialInteraction`.**
   - Integration by parts in `VirialEnergy` and `CentroidVirialEnergy` requires `u` to vanish
     continuously at the outer table cutoff `rmax` (where `pair_action` becomes `0.0`).
     Hard-cut `AzizPotential` at `rmax = 3.5 A` has `u(rmax, rmax) ~ 0.16`, which omits a
     boundary Dirac-delta impulse and biases `CentroidVirialEnergy` by ~5 sigma.
   - `check_virial_boundary(U)` is called once at the API boundary in `check_observable` for
     `VirialEnergy` and `CentroidVirialEnergy`, throwing an `ArgumentError` if the
     free-link-weighted edge discontinuity at `rmax` exceeds `1e-3`.
   - `PairPotentialInteraction(V; ..., cutoff = CutoffMode.Hard)` defaults to `CutoffMode.Hard`,
     keeping all existing calls and golden chains bit-identical. With
     `cutoff = CutoffMode.ShiftedForce`, `start_factors` uses the `C^1` shifted-force potential
     `V_sf(r)` and `prepare_interaction` multiplies both `action` and `derivative` tables by a
     `tau`-independent symmetric `C^2` quintic window `w(r) w(r')` over the outer 15% of
     `[a, rmax]` with `w(rmax) = 0`. Because `w` is independent of `tau`,
     `d/dtau [w(r) w(r') v] = w(r) w(r') dv/dtau` holds identically and `u` vanishes
     continuously at `rmax` with zero boundary impulse.

4. **Wire pair-action gradients into CPU and GPU `CentroidVirialEnergy`.**
   - `centroid_pair_virial_link` reconstructs the exact relative link vectors `(r, r')`
     matching `link_geometry` (including `joint_link` antipode crossings), short-circuits links
     outside `interaction_range(U)`, and evaluates
     `-du/dtau - (A (r . dr) + B (r' . dr') + C (r' . dr + r . dr')) / (2 tau)` with
     `dr = deltaR_{p,j} - deltaR_{q,j}` and `dr' = deltaR_{p',j'} - deltaR_{q',j'}`.
   - Both CPU `add_centroid_pair_virials` and GPU `observe_centroid_virial_workgroup_kernel!`
     dispatch statically on `has_pair_action_gradients(U)`.

## Considered and not adopted

- **Storing separate precomputed `du/dr`, `du/dr'`, `du/d(eta)` tables in `ContactPropagator` and `PairPotentialPropagator`.**
  Extra tables would double to triple table memory (hurting GPU L2 cache and `prepare_interaction`
  time) and introduce a small mismatch between the interpolated gradient table and the exact
  derivative of the interpolated `pair_action`. Differentiating the bilinear and cubic Lagrange
  stencils analytically is exact to machine precision (`< 1e-9` against finite differences),
  zero extra memory, and fused with `du/dtau` in a single stencil read.
- **Accepting hard-truncated `PairPotentialPropagator` tables silently in virial estimators.**
  Measured bias on 3D bulk 4He (`N = 8`, `M = 8`, `rmax = 3.5 A`, hard cutoff) is
  `+6.40 +- 1.22 K` (`5.23 sigma`). Enforcing boundary continuity at construction via
  `check_virial_boundary` prevents silent bias while still allowing naturally vanishing tables
  (such as `HardCorePotential` at `rmax = a + 7 sqrt(sigma)` and `ContactPropagator` at large
  `rmax`) without requiring `CutoffMode.ShiftedForce`.
- **Returning vector gradients from `pair_action_gradients`.**
  Returning a `Vector` would allocate on every pair link; returning the three rotation-invariant
  scalars `(A, B, C)` keeps the interface dimension-generic, allocation-free, and trimmable.

## Consequences

- Finite-difference verification in `test/observables/propagator_virial.jl` and
  `test/system/interface.jl` matches `pair_action_gradients` and the chain-rule derivative
  `d(-u)/d(alpha)|_{alpha=1}` to `< 1e-6` (`~1e-9` to `1e-11` typical) across 1D/2D/3D
  `ContactPropagator`, `PairPotentialPropagator` (`AzizPotential`, `HardCorePotential`), and
  `ScaledInteraction`.
- Exact finite-M agreement (`ThermodynamicEnergy` vs `CentroidVirialEnergy` and `VirialEnergy`)
  holds within statistical error across 2D `ContactPropagator` (periodic box and harmonic trap),
  3D `HardCorePotential`, and 3D bulk 4He `AzizPotential` (`CutoffMode.ShiftedForce`) at
  `M = 8, 16, 32`.
- End-to-end efficiency in `benchmark/estimator_efficiency.jl` (4 seeds, Ryzen 5 5600X):
  - 2D `ContactPropagator` (`N = 4`, `M = 16`, periodic, 1% target): **39.6x** variance
    reduction, **64.7x** wall-time speedup over `ThermodynamicEnergy`.
  - 2D `ContactPropagator` (`N = 4`, `M = 32`, periodic, 1% target): **25.6x** variance
    reduction, **37.3x** wall-time speedup.
  - 3D `HardCorePotential` `PairPotentialPropagator` (`N = 4`, `M = 16`, periodic, 1% target):
    **202.3x** variance reduction, **59.9x** wall-time speedup.
  - 3D bulk 4He `AzizPotential` `PairPotentialPropagator` (`CutoffMode.ShiftedForce`, `N = 8`,
    2% target): **2.48x** variance reduction / **2.41x** wall-time speedup at `M = 16`, and
    **3.58x** variance reduction / **1.46x** wall-time speedup at `M = 32`.
- GPU `KernelEx(CPU(); lanes_per_chain = 8)` reproduces `lanes_per_chain = 1` to `1e-12` for
  both `ContactPropagator` and `PairPotentialPropagator`, and all 32 golden tests remain
  bit-identical.
