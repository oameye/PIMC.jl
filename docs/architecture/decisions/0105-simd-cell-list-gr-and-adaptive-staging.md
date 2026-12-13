# 0105: SIMD CellList neighbor loops, O(N) PairCorrelation g(r), and adaptive staging length

Status: accepted

## Context

Three CPU bottlenecks remained for large-N and large-M simulations on top of the sparse-pair
cell list (ADR 0096, ADR 0100) and auto-vectorised partner geometry kernels (ADR 0098):

1. **Uncached and CellList move loops bypassed SIMD geometry kernels.** In `src/moves.jl`,
   `pair_sum_trial!` only called `slice_pair_link_geometry!` when `!pruned(s) && !is_exact_propagator(s.interaction)`,
   leaving every `CellList`-accelerated (`pruned(s)`) and exact-propagator system on the scalar
   `pair_link` loop. Similarly, `cached_pair_sum`, `cached_window_action`, and the
   `cache_pairs = false` branch of `Displace` ran scalar `for d in 1:dim` loops, recomputing
   interior bead `min_image` separations twice per slice and missing AVX2 vectorisation.
2. **No O(N) radial distribution function g(r).** `PairDistance` accumulates both the pair
   histogram below `rmax` and the global mean-square pair distance over all `N(N - 1)/2` pairs,
   so ADR 0100 explicitly rejected truncating `PairDistance` with `CellList`. Large-N runs
   therefore lacked an O(N) radial distribution observable `g(r)`.
3. **Slow additive staging-length tuning at large M.** `Reshape(slices)` previously tuned
   `slices` only by additive +/-1 per 100 attempts towards a fixed 60-80 % acceptance window.
   At large M (M >= 64), additive tuning needs O(M) tuning windows to move from a suboptimal
   initial staging length, and the 60-80 % target keeps `m` smaller than the ~30-50 % regime
   that minimises autocorrelation time and wall time to a target error.

## Decision

### 1. SIMD vectorisation of CellList and uncached neighbor loops

- Add `indexed_slice_pair_link_geometry!` in `src/geometry.jl`, specialised on `dim in 1:3`
  and `exact::Bool`, writing independent SoA outputs `(rr[k], rr′[k], dd[k])` into
  `Workspace.pair_rr`, `Workspace.pair_rr_next`, and `Workspace.pair_sep[1]` over `k in 1:n`
  with `@simd` (no `@fastmath`, no reduction, zero floating-point reassociation).
- Wire `indexed_slice_pair_link_geometry!` into `pair_sum_trial!`, `cached_pair_sum`, and
  `cached_window_action` when `!has_bead_terms(s.interaction) && j < s.M && s.dim <= 3 && n >= 4`
  (falling back to the scalar loop for `n < 4`, below one 4-wide AVX2 lane). For exact
  propagators, `joint_link` is called only when `rr <= R^2 && rr′ <= R^2`.
- Add `displace_worldline_links_uncached!` in `src/moves.jl` using `worldline_separations!`
  and `worldline_link_geometry` with `Val(1)/Val(2)/Val(3)` for `Displace` when
  `cache_pairs = false`, storing moved-worldline link actions in `Workspace.pair_mutual` with
  immediate `-Inf` early exit on hard-core overlaps before evaluating the old worldline. Also
  vectorise `has_bead_terms` uncached `Displace` with `worldline_squared_distances!`.
- Specialise `visit_cell!` in `src/pruning.jl` on `Val(1)/Val(2)/Val(3)` with precomputed
  `inv(s.L)`, and vectorise `mark_within!`'s fallback scan with `slice_squared_distances!`.
- Every reduction keeps its original sequential order; all seeded chains remain bit-identical.

### 2. O(N) CellList-accelerated PairCorrelation observable

- Export `PairCorrelation(s; nbins = 100, rmax = L / 2)` in `src/observables.jl`, measuring
  the radial distribution function
  `g(r_i) = (2 L^d / V_shell(i)) <n_i> / <N(N - 1)>` for `0 < rmax <= L / 2` (normalised to
  `g(r) = 1` for an uncorrelated uniform gas).
- When `cells_active(s)` holds under the `Primitive` action and the triangle-inequality cell
  neighborhood `D_max = rmax * (1 + 1e-9) + 2 * max_radius` covers at most 25 % of the cell
  grid, `observe!(::PairCorrelation, ::System)` queries `collect_pairs_within_cells!` once per
  particle `p in 1:(N - 1)` for candidates `q > p` and evaluates all `M` slices per pair via
  AVX2 `worldline_squared_distances!`.
- Under `TakahashiImada` (shifted observed beads) or when the cell neighborhood exceeds 25 %
  of the grid, `observe!` falls back to the `matrix_squared_distances!` scan.
- Because every pair hit in bin `i` adds the same constant weight `2 L^d / V_shell(i)`, the
  O(N) `CellList` path produces bit-identical histogram means and errors to the O(N^2) scan.

### 3. Adaptive staging length tuning in Reshape

- Extend `Reshape` with concrete `Float64` fields `target_low`, `target_high`, and `scale`
  via keyword arguments `Reshape(slices; weight = 1.0, target = (0.6, 0.8), scale = 1.0)`.
- Defaults `(0.6, 0.8)` and `scale = 1.0` preserve the existing additive +/-1 rule
  bit-identically for all existing callers and golden files.
- With `scale > 1.0` (for example `target = (0.3, 0.5), scale = 1.25`), `tune!` updates
  `slices` geometrically (`ceil(Int, slices * scale)` when `rate > target_high`,
  `floor(Int, slices / scale)` when `rate < target_low`), converging across large `M` in
  `O(log M)` tuning windows during `thermalise!`.
- `tune!` runs only during `thermalise!` and is strictly frozen during `measure!`, preserving
  exact detailed balance with zero allocations.

## Measurements

Single-thread measurements (Julia 1.13.5, AVX2).

### Part 1: SIMD CellList moves (`cache_pairs = false`)

2D `ContactInteraction(1.0; rmax = 1.5, ngrid = 24)`, fixed density `rho = 1/4` (`L = sqrt(4N)`),
`M = 16`, `beta = 2.0`, `lambda = 0.5`:

| N | Base Displace (us) | New Displace (us) | Gain | Base Reshape (us) | New Reshape (us) | Gain |
|---:|---:|---:|---:|---:|---:|---:|
| 256 | 7.30 | 6.17 | +18.3% | 2.74 | 2.46 | +11.4% |
| 1024 | 4.04 | 3.55 | +13.8% | 2.62 | 2.41 | +8.7% |
| 4096 | 3.73 | 3.26 | +14.4% | 2.69 | 2.30 | +17.0% |

3D `PairPotentialInteraction(HardCorePotential(0.2); rmax = 1.2, ngrid = 24)`, fixed density
`rho = 1/2` (`L = (2N)^(1/3)`), `M = 32`, `beta = 1.0`, `lambda = 0.5`:

| N | Base Displace (us) | New Displace (us) | Gain | Base Reshape (us) | New Reshape (us) | Gain |
|---:|---:|---:|---:|---:|---:|---:|
| 256 | 29.13 | 23.93 | +21.7% | 10.52 | 8.70 | +20.9% |
| 1024 | 27.89 | 23.65 | +17.9% | 12.26 | 9.29 | +32.0% |

### Part 2: PairCorrelation g(r) O(N) CellList vs O(N^2)

2D `ContactInteraction(1.0; rmax = 1.5, ngrid = 24)`, `rho = 1/4`, `M = 16`, `nbins = 50`,
`rmax = 3.0`:

| N | Brute O(N^2) (us/call) | CellList O(N) (us/call) | Speedup |
|---:|---:|---:|---:|
| 256 | 686.2 | 109.1 | 6.29x |
| 1024 | 9 925.6 | 556.0 | 17.85x |
| 4096 | 261 298.5 | 2 833.6 | 92.21x |

### Part 3: Adaptive staging length efficiency

2D `HarmonicTrap(16.0)`, `N = 4`, `M = 128`, `beta = 8.0`, `lambda = 0.5`, 6 000 thermalisation
steps, 80 000 measurement steps (`every = 20`), efficiency reported as wall time `t(1%)` to
reach 1 % relative energy error:

| Configuration | Tuned `m` | Acc | `tau_int` | `t_meas` (s) | `t(1%)` (s) |
|---|---:|---:|---:|---:|---:|
| Fixed small `m = 3` (unadapted) | 3 | 0.93 | 57.7 | 0.036 | 0.639 |
| Fixed large `m = 120` (unadapted) | 120 | 0.12 | 17.9 | 0.157 | 0.199 |
| Adaptive `Reshape(3; target=(0.3,0.5), scale=1.25)` | 30 | 0.45 | 10.3 | 0.069 | 0.041 |
| Adaptive `Reshape(120; target=(0.3,0.5), scale=1.25)` | 30 | 0.44 | 13.5 | 0.068 | 0.060 |

Adaptive geometric tuning converges to `m = 30` from both `m = 3` and `m = 120` within 6 000
steps, cutting autocorrelation time by 5.6x and wall time to 1 % error by 15.6x vs fixed `m = 3`
and 4.9x vs fixed `m = 120`.

## Not adopted

- **Truncating `PairDistance` with `CellList`.** `PairDistance` also reports the global
  mean-square pair distance over all pairs; `PairCorrelation` cleanly separates `g(r)` within
  `rmax <= L / 2` without breaking `PairDistance`'s contract.
- **Changing default `Reshape(slices)` tuning parameters.** Keeping `target = (0.6, 0.8)` and
  `scale = 1.0` as defaults preserves all existing golden workloads bit-identically while
  exposing geometric multi-scale tuning cleanly via keywords.
- **`@fastmath` or reduction reassociation.** Forbidden in acceptance ratios and estimators;
  all SIMD loops perform independent SoA writes only.

## Validation

- `test/system/large_n_pairs.jl`: bit-identical uncached + `CellList` chains in 1D, 2D, 3D.
- `test/system/cell_list_swap_and_obs.jl`: `CellList` `Swap` and energy observables pass.
- `test/system/simd_cell_list_gr_adaptive_staging.jl`: bit-identical `PairCorrelation`
  O(N) vs O(N^2) in 1D/2D/3D, `g(r) = 1` ideal gas verification, zero allocations, adaptive
  `Reshape` convergence from below and above, strict freeze during `measure!`, and exact
  finite-M stationarity.
- Quality gates: `concrete_types`, `aqua`, `explicit_imports`, `inference`, and `golden` all
  pass.
