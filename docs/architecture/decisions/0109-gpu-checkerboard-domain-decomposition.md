# 0109: Checkerboard spatial domain decomposition on GPU (`CheckerboardEx`)

Status: accepted

Follows ADR 0087 (`KernelEx` and `Chains`), ADR 0095 (parallel scaling regimes), ADR 0099 (uncached pairs and `CellList` on GPU), ADR 0103 (workgroup-per-chain `lanes_per_chain`), and ADR 0106 (GPU worm warp and `MultiTryDisplace`), completing the ultra-large-$N$ GPU scaling item of `#144`.

## Context

`KernelEx` parallelises across replicas ($R$) and, with `lanes_per_chain = W <= 64`, across up to 64 lanes within each chain. At ultra-large particle counts ($N = 1{,}024$ to $65{,}536$), however, users typically run only $R = 1$ to $16$ chains:

1. **SM underutilization.** Even with `lanes_per_chain = 32`, $R = 1$ to $4$ chains launch only 1 to 4 workgroups on a 188-SM GPU (NVIDIA RTX PRO 6000 Blackwell), leaving >95% of the device idle.
2. **Serial $O(N M)$ sweep time.** Updating all $N M$ beads sequentially on one workgroup cannot scale across spatial volume.
3. **Unpruned `PrimitivePairInteraction` cost.** Because `PrimitivePairInteraction` has `interaction_range = Inf` (a link action is nonzero if either end is within `rmax`), `CellList` pruning is inactive on standard single-particle moves, causing $O(N)$ work per move on CPU and GPU.

Following Anderson et al. (CPC 184, 1524 (2013), arXiv:1211.1646) and HOOMD-blue (arXiv:1509.04692), spatial checkerboard domain decomposition parallelises *within* a single chain across all active spatial cells simultaneously while preserving exact finite-$M$ detailed balance.

## Decision

### 1. Public API (`CheckerboardEx`)

- Export `CheckerboardEx(backend = HostLoop(); layout = ChainLast(), ncells = 0, worldline_sweeps = 1)` as a concrete `AbstractExecutor` with zero `Union` types and concrete fields (`backend`, `layout`, `ncells`, `worldline_sweeps`).
- Works through the standard `Replicas`, `thermalise!`, and `measure!` interface on both `HostLoop()` (CPU threads) and any `KernelAbstractions.Backend` (`KernelAbstractions.CPU()`, `CUDABackend()`, `ROCBackend()`, `oneAPIBackend()`).
- One step of `thermalise!` or `measure!` performs one full checkerboard sweep over all $N M$ beads of every chain, plus `worldline_sweeps` whole-worldline `Displace` checkerboard passes when the box fits at least four cells of width exceeding `r_cut + 2 * max_radius`.
- Boundary validation (`check_checkerboard`) throws `ArgumentError` unless the system uses `Canonical()`, `Sector.Z`, `Primitive()`, `1 <= dim <= 3`, a finite-range interaction (`NoInteraction`, `PrimitivePairInteraction`, `ContactInteraction`, `PairPotentialInteraction`, or `ScaledInteraction` thereof), and an even `ncells >= 4` with cell width `L / ncells > r_cut`.

### 2. Exact Detailed Balance Algorithm (`docs/derivations.md` §28)

1. **Shifted $2^d$-color spatial grid.** Each sweep draws a uniform random grid origin shift $\vec{\xi} \in [0, L)^d$ (shifting the cell boundaries, not the particles) so ergodicity across cell boundaries is preserved. Cells are partitioned into $2^d$ colors by coordinate parity $(c_1 \bmod 2, \dots, c_d \bmod 2)$ with $n_c \ge 4$ even and $h = L / n_c > r_{\mathrm{cut}}$. Distinct cells of the same color are separated by at least one full cell width $h > r_{\mathrm{cut}}$, so no two active beads in distinct cells can interact.
2. **Non-adjacent imaginary-time slice grouping.** Slices $1 \dots M$ are partitioned into non-adjacent groups (2 groups for even $M$: even then odd; 3 groups for odd $M \ge 3$). All slices in a group are updated concurrently in one kernel launch per color, multiplying GPU parallelism by $\lfloor M/2 \rfloor$ and reducing kernel launches to $2 \cdot 2^d$ per sweep for even $M$.
3. **Single-bead torus Lévy bridge with symmetric cell-boundary rejection.** Within each active cell $C$ on slice $j$, the owning work-item iterates deterministically over beads in $C$ using a register-only counter-based Philox4x32-10 stream keyed by `(key, cell, slice, sweep, chain)`. It proposes $x'$ from the exact 2-link torus Lévy bridge between adjacent slices $j - 1$ and $j + 1$, immediately rejects if $\mathrm{cell}_\xi(x') \neq C$ (strictly symmetric between $x \to x'$ and $x' \to x$), and otherwise accepts with standard Metropolis probability against the $3^d$ neighboring cells. Kinetic propagators cancel identically; no `@fastmath` is used.
4. **Whole-worldline checkerboard `Displace` pass.** Bins worldlines by center bead into an even grid $n_{c,\mathrm{wl}} \ge 4$ with width $h_{\mathrm{wl}} > r_{\mathrm{cut}} + 2 R_{\max}$, proposing rigid shifts for 1-cycle worldlines (`next[p] == p`) with symmetric center-bead boundary rejection. Because rigid translations preserve every worldline's radius and cycle, $R_{\max}$ and $n_{c,\mathrm{wl}}$ are invariant across the pass.
5. **Parallel $O(N M)$ `ThermodynamicEnergy` observation.** Reuses the device per-slice cell list to evaluate kinetic, potential, and pair energy derivatives in parallel across all `(chain, slice, cell)` work-items, followed by a 64-lane workgroup reduction per chain. Also adds `Adapt.@adapt_structure PairCorrelation` in `PIMCKernelAbstractionsExt`.

### 3. Bit-identical fast path for large-$N$ straight-worldline initialization

In `src/system.jl`, `has_forbidden_link` and `has_soft_overlap` are called during `place_paths!` only for straight worldlines; skipping pairs beyond the interaction cutoff and evaluating one link instead of $M$ identical links leaves initial configurations bit-identical while cutting `System(..., N = 32768)` setup time by >100x.

## Measurements on NVIDIA RTX PRO 6000 Blackwell (`scc214`)

All GPU runs were executed on `scc214` (1x NVIDIA RTX PRO 6000 Blackwell Server Edition, 98 GB VRAM; AMD EPYC 9825, 8 dedicated CPU cores via `-pe smp 8` for `ThreadedEx`; Julia 1.13.2) via `benchmark/gpu_checkerboard_benchmark.jl --verify --cuda` (`M = 16`, `cache_pairs = false`, `ChainLast()`, `worldline_sweeps = 0`).

### 1. Numerical verification (`KernelAbstractions.CPU()` vs `CUDABackend()`)

| Model | `E_cpu` | `E_gpu` | `rel_diff` |
|---|---:|---:|---:|
| 2D `ContactInteraction` | 35.254177 | 35.254177 | `0.000e+00` |
| 3D `HardCorePotential` | 43.144026 | 43.144026 | `0.000e+00` |
| 3D bulk He-4 `AzizPotential` (`ShiftedForce`) | 199.701686 | 199.701686 | `0.000e+00` |

### 2. 2D `ContactInteraction` ($n = 0.05$, $r_{\mathrm{cut}} = 1.5$, $M = 16$, $\beta = 1.0$, $\lambda = 0.5$)

| $N$ | $R$ | 8t CPU (Mbead/s) | 8t CPU (sw/s) | GPU CB (Mbead/s) | GPU CB (sw/s) | VRAM (MB) | Speedup vs 8t CPU |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1024 | 1 | 0.59 | 35.71 | 3.82 | 233.44 | 0.6 | **6.54x** |
| 1024 | 4 | 2.26 | 137.80 | 13.55 | 826.73 | 2.2 | **6.00x** |
| 4096 | 1 | 1.28 | 19.51 | 12.13 | 185.15 | 2.2 | **9.49x** |
| 4096 | 4 | 5.08 | 77.45 | 39.93 | 609.32 | 9.0 | **7.87x** |
| 16384 | 1 | 1.41 | 5.37 | 28.14 | 107.35 | 9.0 | **19.97x** |
| 16384 | 4 | 4.76 | 18.17 | 54.40 | 207.51 | 36.0 | **11.42x** |
| 32768 | 1 | 1.07 | 2.05 | 29.75 | 56.75 | 18.0 | **27.68x** |
| 32768 | 4 | 4.29 | 8.18 | 59.91 | 114.27 | 71.9 | **13.97x** |

### 3. 3D `HardCorePotential` ($a = 0.2$, $\rho = 0.05$, $r_{\mathrm{cut}} = 1.0$, $M = 16$, $\beta = 1.0$, $\lambda = 0.5$)

| $N$ | $R$ | 8t CPU (Mbead/s) | 8t CPU (sw/s) | GPU CB (Mbead/s) | GPU CB (sw/s) | VRAM (MB) | Speedup vs 8t CPU |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1024 | 1 | 0.19 | 11.55 | 1.10 | 67.29 | 0.7 | **5.83x** |
| 1024 | 4 | 0.76 | 46.47 | 3.88 | 237.08 | 2.7 | **5.10x** |
| 4096 | 1 | 0.47 | 7.15 | 2.66 | 40.60 | 2.7 | **5.68x** |
| 4096 | 4 | 1.86 | 28.45 | 9.75 | 148.72 | 10.7 | **5.23x** |
| 16384 | 1 | 0.57 | 2.19 | 10.49 | 40.02 | 10.8 | **18.31x** |
| 16384 | 4 | 2.21 | 8.42 | 25.20 | 96.15 | 43.4 | **11.41x** |
| 32768 | 1 | 0.59 | 1.13 | 17.16 | 32.73 | 21.6 | **28.91x** |
| 32768 | 4 | 2.17 | 4.13 | 32.44 | 61.88 | 86.6 | **14.97x** |

### 4. 3D bulk $^4\text{He}$ `AzizPotential` (`PrimitivePairInteraction`, `CutoffMode.ShiftedForce`, $\rho = 0.021836\,\text{\AA}^{-3}$, $r_{\mathrm{cut}} = 6.0\,\text{\AA}$, $M = 16$, $\beta = 0.5\,\text{K}^{-1}$, $\lambda = 6.0596\,\text{K}\cdot\text{\AA}^2$)

| $N$ | $R$ | 8t CPU (Mbead/s) | 8t CPU (sw/s) | GPU CB (Mbead/s) | GPU CB (sw/s) | VRAM (MB) | Speedup vs 8t CPU |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1024 | 1 | 0.05 | 3.07 | 0.14 | 8.38 | 0.6 | **2.73x** |
| 1024 | 4 | 0.19 | 11.89 | 0.28 | 16.80 | 2.6 | **1.41x** |
| 4096 | 1 | 0.01 | 0.20 | 0.14 | 2.08 | 2.5 | **10.43x** |
| 4096 | 4 | 0.05 | 0.80 | 0.54 | 8.17 | 10.1 | **10.20x** |
| 16384 | 1 | 0.003 | 0.01 | 0.79 | 3.00 | 10.2 | **231.47x** |
| 16384 | 4 | 0.012 | 0.05 | 3.07 | 11.73 | 40.7 | **247.98x** |
| 32768 | 1 | 0.002 | 0.003 | 1.67 | 3.18 | 20.4 | **1,020.11x** |
| 32768 | 4 | 0.005 | 0.009 | 6.50 | 12.39 | 81.4 | **1,383.59x** |

On pruned short-range systems (`ContactInteraction` and `HardCorePotential`, where CPU already uses $O(1)$-per-move `CellList`), single-chain ($R = 1$) GPU checkerboard delivers **27.7x to 28.9x** speedup over CPU at $N = 32{,}768$ in under 22 MB of VRAM, and $R = 4$ delivers **14.0x to 15.0x** over 8-core EPYC 9825 in under 87 MB of VRAM. On bulk 3D $^4\text{He}$ (`PrimitivePairInteraction`), where CPU falls back to $O(N)$ pair scans, GPU checkerboard scales $O(1)$ per bead across all SMs and reaches **1,020x** ($R = 1$) and **1,384x** ($R = 4$) at $N = 32{,}768$.

## Alternatives not adopted

- **Atomic linked-list construction (`Atomix.@atomic`)**: Would add a new package dependency and produce non-deterministic per-cell particle ordering across runs. Parallel bead-to-cell assignment followed by deterministic per-`(chain, slice)` linking requires zero new dependencies and guarantees bit-for-bit identical trajectories across `HostLoop`, `KernelAbstractions.CPU()`, and `CUDABackend()`.
- **Adding checkerboard flags onto `KernelEx`**: `KernelEx` steps are single-particle moves with shared/per-chain Philox streams matching `HostLoop` 1-to-1; a checkerboard step is a full spatial sweep over all $N M$ beads. Separating `CheckerboardEx <: AbstractExecutor` keeps both types minimal, concrete, and semantically unambiguous.
- **Single-slice-at-a-time launching**: Launching one slice at a time requires $M \cdot 2^d$ launches per sweep and leaves the GPU underutilized at $N = 1{,}024$ to $4{,}096$ in 3D. Updating all non-adjacent slices concurrently cuts launch overhead by $\lfloor M/2 \rfloor$ and multiplies occupancy by the same factor.

## Consequences

- `CheckerboardEx` completes the `#144` GPU scaling roadmap from $N = 1$ (`KernelEx` 1-thread-per-chain) through $N = 64\text{--}512$ (`KernelEx` `lanes_per_chain = 32`) up to $N = 1{,}024\text{--}65{,}536$ (`CheckerboardEx` spatial domain decomposition).
- `test/moves/gpu_checkerboard.jl` verifies boundary validation, `HostLoop` vs `KernelAbstractions.CPU()` agreement (`rtol = 1e-12`), invariants, and exact finite-$M$ stationarity (energy and $g(r)$) in 2D and 3D across `ContactInteraction`, `HardCorePotential`, and bulk $^4\text{He}$ `AzizPotential` (`CutoffMode.ShiftedForce`).
- `benchmark/gpu_checkerboard_benchmark.jl` provides a reproducible public-API benchmark and CUDA verification runner.
