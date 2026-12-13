# 0107: GPU `CentroidVirialEnergy` and `PairCorrelation` $g(r)$ on `KernelEx`

Status: accepted

Follows ADR 0102 (`#262`, `CentroidVirialEnergy`), ADR 0103 (`#265`, workgroup-per-chain `lanes_per_chain`), ADR 0104 (`#267`, C1 shifted-force cutoff for bulk $^4\text{He}$), ADR 0105 (`#268`, $O(N)$ `CellList` `PairCorrelation` $g(r)$), and ADR 0106 (`#269`, workgroup-per-chain worm moves and `MultiTryDisplace`) for `#144`.

## Context

After ADR 0106, `KernelEx(backend; lanes_per_chain = W)` could run the full canonical and grand-canonical worm move suite with `CellList` and `cache_pairs = false` on a GPU, and had a workgroup-parallel kernel for `ThermodynamicEnergy`. Two essential production observables were not yet fully integrated on GPU:

1. **`CentroidVirialEnergy` on `KernelEx`:** `CentroidVirialEnergy` already had `Adapt.@adapt_structure` and `batched`/`chain_observable` support for `lanes_per_chain = 1`, but lacked a workgroup-parallel kernel for `lanes_per_chain > 1`, so every measurement under `W = 32` fell back to 1-thread-per-chain (`observe_kernel!`), serializing the $O(N \cdot n_{\text{near}} \cdot M)$ pair-virial loop (such as bulk 3D $^4\text{He}$ with `AzizPotential`, `CutoffMode.ShiftedForce`, and `CellList`).
2. **`PairCorrelation` $g(r)$ on `KernelEx`:** `PairCorrelation` was missing `Adapt.@adapt_structure PairCorrelation` in `PIMCKernelAbstractionsExt`, so device transfer failed on GPU backends, and it had no workgroup-parallel kernel for `lanes_per_chain > 1`.

Closing both gaps allows a single GPU to run complete 3D bulk $^4\text{He}$ and 2D BKT worm PIMC measurements (energy with $O(1)$ variance in $M$, radial distribution function $g(r)$, superfluid fraction, and condensate fraction) entirely on-device.

## Decision

### 1. Shared single-source-of-truth helpers in `src/observables.jl`

- **`centroid_cycle_kinetic!(e::CentroidVirialEnergy, s::System)`:** Factors out the permutation cycle unwrapping, integer winding snap, centroid deviation buffer `e.delta`, and cycle kinetic term $dK/(2\beta) - \sum_C |W_C L|^2 / (4\lambda\beta^2 l_C)$ so both CPU `centroid_virial_energy` and the GPU workgroup kernel share one canonical implementation.
- **`centroid_pair_virial_bead(U, r, delta, p, q, j, dim, L, invL, τ, λ)`:** Inline pair-virial evaluation $U(r_{pq,j}) + \frac{1}{2}(\delta R_{p,j} - \delta R_{q,j}) \cdot \nabla U(r_{pq,j})$ specialized on `dim in 1:3` with `min_image_inv`, shared by `add_centroid_pair_virials` and the GPU workgroup kernel.
- **`pair_correlation_uses_cells(g::PairCorrelation, s::System)`** and **`bead_squared_distance` / `matrix_pair_squared_distance`:** Shared cell-list eligibility check and bit-identical minimum-image squared-distance helpers (matching `worldline_squared_distances!` and `matrix_squared_distances!`).

### 2. Workgroup-parallel `CentroidVirialEnergy` (`observe_centroid_virial_workgroup_kernel!`)

- Lane 1 calls `centroid_cycle_kinetic!(o, s)` to populate `o.delta` and obtain the cycle kinetic energy, followed by `@synchronize()`.
- External potential + virial (`!(s.potential isa NoPotential)`): under `Primitive()` with `dim <= 3`, all `W` lanes split the $N M$ beads using a race-free per-lane gradient scratch `@localmem Float64 (3, W)` (`view(g_smem, 1:dim, lane)`); under `TakahashiImada()` or `dim > 3`, lane 1 evaluates `centroid_virial_potential` and `centroid_force_virial` serially.
- Pair virial (`interacting(s.interaction)`):
  - When `cells_active(s)` holds, for each particle `p in 1:(N - 1)`, lane 1 queries `mark_within!` via `CellList`, broadcasts `n_cand = s.work.nnear[]`, and all `W` lanes split the `n_cand * M` `(k, j)` items (skipping `q <= p`), accumulating into lane-local `Float64` sums.
  - Otherwise, all `W` lanes split the `(N - p) * M` `(q, j)` items per particle `p` with `apart(s, p, q, 0.0)` pruning.
- Both external and pair sums reduce via `wg_sum` in `@localmem Float64 (W,)`, and lane 1 pushes the final energy to `o.acc` when `active` holds. Zero `@fastmath` is used.

### 3. GPU `PairCorrelation` $g(r)$ (`Adapt` + `observe_pair_correlation_workgroup_kernel!`)

- Registers `Adapt.@adapt_structure PairCorrelation` in `PIMCKernelAbstractionsExt`, enabling `lanes_per_chain = 1` (`observe_kernel!`) on all KernelAbstractions backends.
- For `lanes_per_chain = W > 1`, `observe_pair_correlation_workgroup_kernel!(b, observable, Val(W), Val(B))` uses a bank-conflict-free `@localmem Int32 (W, B)` histogram tile with `B = 4096 ÷ W` (fixed 16 KB shared memory for every `W in (2, 4, 8, 16, 32, 64)`, giving `B = 128` bins per tile at `W = 32` so the default `nbins = 100` completes in a single pass, and arbitrary `nbins > B` tiles cleanly over `bin_lo:B:nbins`).
- Each lane increments only its own row `hist_smem[lane, i - bin_lo + 1] += Int32(1)` with zero atomics and zero race conditions, using `CellList` (`collect_pairs_within_cells!`) when `pair_correlation_uses_cells(o, s)` holds, direct `s.r` scanning under `Primitive()`, and lane-1 `observed_slice` + parallel pair scanning under `TakahashiImada()`.
- After `@synchronize()`, each lane reduces disjoint bins `b_idx in lane:W:tile_len` across `l in 1:W` and writes `Float64(cnt) * (2 L^d / radial_shell_volume(dim, Δ, i))` via `add_numerator!`. Lane 1 records the denominator `M * N * (N - 1)` and calls `end_sample!`.

## Measurements on NVIDIA RTX PRO 6000 Blackwell (`scc214`)

All GPU measurements were run on `scc214` (1x NVIDIA RTX PRO 6000 Blackwell Server Edition, 98 GB VRAM; AMD EPYC 9825; Julia 1.13.2) via `benchmark/gpu_centroid_virial_and_gr_benchmark.jl` (`cache_pairs = false`, `ChainLast()`).

### 1. Exact numerical verification (`HostLoop` vs `GPU 1t` vs `GPU 32w`, `R = 16`)

| Workload / Observable | N | M | `HostLoop` | `GPU 1t` | `GPU 32w` | `rel(1t, 32w)` | `rel(H, 32w)` |
|---|---:|---:|---:|---:|---:|---:|---:|
| Periodic 2D `OpticalLattice` CV | 8 | 16 | 10.882155 | 10.882155 | 10.882155 | `0.00e+00` | `0.00e+00` |
| 2D `HarmonicTrap` + `HarmonicInteraction` CV | 8 | 16 | 24.911386 | 24.911386 | 24.911386 | `1.43e-16` | `1.43e-16` |
| 2D GC Worm `ContactInteraction` + `CellList` $g(r)$ | 32 | 16 | 3.179752 | 3.179752 | 3.179752 | `3.25e-16` | `3.25e-16` |
| 3D $^4\text{He}$ `AzizPotential` `ShiftedForce` CV | 64 | 40 | 68.044975 | 68.044975 | 68.044975 | `3.55e-15` | `3.34e-15` |
| 3D $^4\text{He}$ $g(r)$ (`nbins = 100`, single tile) | 64 | 40 | 2.543192 | 2.543192 | 2.543192 | `6.54e-15` | `6.54e-15` |
| 3D $^4\text{He}$ $g(r)$ (`nbins = 200`, multi-tile) | 64 | 40 | 3.607509 | 3.607509 | 3.607509 | `3.76e-15` | `3.76e-15` |

For $g(r)$ rows, columns 4 to 6 report $\max g(r)$ and columns 7 to 8 report the relative $L_2$ norm difference across all bins.

### 2. End-to-end 3D bulk $^4\text{He}$ throughput and variance reduction (`AzizPotential`, `CutoffMode.ShiftedForce`, `CellList`, $\beta = 0.5\ \text{K}^{-1}$, measuring `ThermodynamicEnergy` + `CentroidVirialEnergy` + `PairCorrelation(nbins = 100)` every 50 steps)

| Mode | N | M | R | Time (s) | ksteps/s | ns/bead-step | `32w / 1t` | `VarRed` $(\sigma_{\text{th}}/\sigma_{\text{cv}})^2$ | Combined eff. gain vs `1t`+`Th` | $g(r)$ peak |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `GPU 1t` | 64 | 40 | 2048 | 56.15 | 54.7 | 7.1395 | 1.0x | 13.5x | 1.0x | 1.60 @ 3.03 Å |
| `GPU 32w` | 64 | 40 | 512 | 1.39 | **554.0** | **0.7051** | **10.1x** | **14.0x** | **141x** | 1.60 @ 3.03 Å |
| `GPU 1t` | 64 | 80 | 1024 | 107.63 | 14.3 | 13.6864 | 1.0x | 52.8x | 1.0x | 1.70 @ 3.03 Å |
| `GPU 32w` | 64 | 80 | 256 | 2.37 | **162.3** | **1.2035** | **11.4x** | **54.3x** | **619x** | 1.71 @ 3.03 Å |
| `GPU 1t` | 128 | 40 | 1024 | 120.54 | 12.7 | 15.3279 | 1.0x | 16.5x | 1.0x | 1.63 @ 2.97 Å |
| `GPU 32w` | 128 | 40 | 256 | 3.44 | **111.7** | **1.7482** | **8.8x** | **16.3x** | **143x** | 1.66 @ 2.97 Å |
| `GPU 1t` | 128 | 80 | 512 | 144.44 | 3.5 | 27.5489 | 1.0x | 41.2x | 1.0x | 1.86 @ 2.79 Å |
| `GPU 32w` | 128 | 80 | 256 | 4.04 | **63.4** | **1.5403** | **18.1x** | **41.0x** | **742x** | 1.86 @ 2.79 Å |

In a longer `GPU 32w` (`R = 256`, `therm = 25,000..30,000`, `meas = 10,000`) 3D bulk $^4\text{He}$ run at `N = 64`, `CentroidVirialEnergy` standard error remains flat as `M` doubles (`0.049 K/atom` at `M = 40` to `0.051 K/atom` at `M = 80`), whereas `ThermodynamicEnergy` error grows with `M` (`0.072 K/atom` to `0.115 K/atom`, variance reduction rising from `2.1x` to `5.2x`).

### 3. End-to-end 2D BKT `GrandCanonical` worm + `CellList` + `PairCorrelation` $g(r)$ (`N0 = 64`, `M = 16`, `nbins = 80`)

| Mode | R | Time (s) | ksteps/s | `32w / 1t` | `<N>` | `E_th` | $\max g(r)$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `GPU 1t` | 2048 | 22.67 | 180.6 | 1.0x | 88.64 +/- 0.13 | 584.35 +/- 2.28 | 2.3875 |
| `GPU 32w` | 512 | **0.80** | **1,286.9** | **7.1x** | 88.71 +/- 0.26 | 582.06 +/- 4.66 | 2.3804 |

## Alternatives not adopted

- **Atomic histogram updates (`Atomix.jl`) for `PairCorrelation`:** Adding an external atomic dependency increases binary/precompilation footprint and introduces contention on peak $g(r)$ bins. Private per-lane `@localmem Int32 (W, B)` tiles are 100% dependency-free, bank-conflict-free, deterministic, and portable across CUDA, AMDGPU, oneAPI, and SPIR-V/PoCL.
- **Parallelizing cycle unwrapping in `CentroidVirialEnergy`:** Unwrapping permutation cycles is sequential along `s.next` and takes $O(N M)$ scalar operations, which is negligible compared to the $O(N \cdot n_{\text{near}} \cdot M)$ pair-virial loop in interacting systems. Running `centroid_cycle_kinetic!` on lane 1 keeps the implementation single-source-of-truth and avoids extra synchronization.

## Consequences

- `CentroidVirialEnergy` and `PairCorrelation` $g(r)$ now run end-to-end on GPU under both `lanes_per_chain = 1` and `lanes_per_chain = W > 1`, with `CellList` acceleration and machine-precision agreement against `HostLoop`.
- `test/moves/gpu_centroid_virial_and_gr.jl` verifies exact numerical agreement (`HostLoop` vs `1t` vs `W`-lane) across `OpticalLattice`, 2D harmonic + interaction (`Canonical` and `GrandCanonical` worm), 2D `ContactInteraction` + `CellList`, 3D bulk $^4\text{He}$ (`AzizPotential`, `CutoffMode.ShiftedForce`, `CellList`), multi-tile `nbins = 200` binning at `W = 32`, and `TakahashiImada`.
- `benchmark/gpu_centroid_virial_and_gr_benchmark.jl` provides a reproducible public-API GPU verification and benchmark runner.
