# 0110: Checkerboard-parallel bosonic permutations and on-device parallel observables (`CheckerboardEx`)

Status: accepted

Follows ADR 0107 (GPU `CentroidVirialEnergy` and `PairCorrelation` on `KernelEx`) and ADR 0109 (`CheckerboardEx` spatial domain decomposition), upgrading `CheckerboardEx` (`#272`, `#144`) from distinguishable Boltzmannons with `ThermodynamicEnergy` alone to a full bosonic superfluidity GPU engine with parallel 2-particle link permutations and on-device parallel `WindingNumber`, `WindingSuperfluidFraction`, `CentroidVirialEnergy`, and `PairCorrelation` $g(r)$.

## Context

ADR 0109 introduced `CheckerboardEx` for ultra-large-$N$ ($N = 1{,}024$ to $32{,}768$) GPU simulations, but left two gaps for bosonic superfluidity physics at large $N$:

1. **No bosonic permutations.** `CheckerboardEx` sampled only distinguishable Boltzmannons (single-bead Lévy bridges and 1-cycle whole-worldline `Displace`), leaving `s.next` and `s.prev` fixed at the identity permutation.
2. **Serial observable bottlenecks.** Only `ThermodynamicEnergy` had parallel device kernels in `CheckerboardEx`; `WindingNumber`, `WindingSuperfluidFraction`, `CentroidVirialEnergy`, and `PairCorrelation` fell back to 1-work-item-per-chain `observe_kernel!` (an $O(N^2 M)$ bottleneck for $g(r)$ and serial $O(N M)$ on 1 GPU thread for winding and centroid virial at $R = 1$).

## Decision

### 1. Public API (`CheckerboardEx`)

Extend `CheckerboardEx` with two concrete integer keyword arguments (zero `Union` types):

- `permute_sweeps::Int = 0`: number of checkerboard-parallel bosonic 2-particle permutation passes per sweep (`0` preserves Boltzmannon behavior; `>= 1` enables bosonic exchange).
- `permute_slices::Int = 0`: number of links $m$ in the closing permutation window (`0` selects the largest $m \in 1:\min(M - 1, 8)$ with $\sqrt{2\lambda m \tau} \le 0.35 (L / n_c)$, or `1` for $M = 1$; explicit values are validated against $1 \le m \le \max(1, M - 1)$).

### 2. Exact Detailed Balance Checkerboard 2-Particle Permutations (`docs/derivations.md` §29)

On a freshly shifted $2^d$-color grid ($n_c \ge 4$ even, $h = L / n_c > r_{\mathrm{cut}}$, random origin $\vec{\xi} \in [0, L)^d$), each active cell $C$ of color `col` identifies its eligible set $E(C)$ of particles whose beads on slices $j_0 = M - m + 1$ through $M$ all reside in $C$. For $k = |E(C)| \ge 2$, the owning work-item executes $k$ sequential pair-swap proposals using a register-only counter-based Philox4x32-10 stream:

1. Draw a uniform distinct ordered pair $(p, q)$ from $E(C)$ with probability $1 / (k(k - 1))$.
2. Propose swapping the slice-$M$ closing links (`next[p] <-> next[q]`, updating `prev[next[p]]` and `prev[next[q]]`). For $m \ge 2$, redraw the $m - 1$ interior beads $j_0 + 1 \dots M$ of $p$ and $q$ from exact $m$-link torus Lévy bridges into a preallocated per-color device buffer (`perm_buf`, `perm_pot`) and reject immediately if any proposed interior bead leaves $C$.
3. Because every accepted swap preserves $E(C)$ and $k$, the pair-selection ratio is $1$, the cell-confinement indicator is strictly symmetric, and all $2m$ single-link kinetic propagators cancel identically, leaving the exact Metropolis acceptance ratio $\min(1, \exp(\Delta \ln \rho_0 - \tau \Delta V_{\mathrm{int}} + \Delta U_{\mathrm{pair}}))$ evaluated in `Float64` without `@fastmath`.
4. Across distinct cells of the same color, modified interior beads are separated by at least $h > r_{\mathrm{cut}}$ (so per-slice cell lists remain invariant and pair evaluations are race-free), and because `s.next` is a bijection, the modified link entries `next[p], next[q], prev[next[p]], prev[next[q]]` are disjoint across all cells.

**Topological note on `Sector.Z` winding.** Local checkerboard 2-particle permutations sample all permutation cycles ($S_N$) in $O(1)$ work per particle at arbitrary $N$ and sample `WindingSuperfluidFraction` ergodically when $\sqrt{4\lambda m \tau}$ is comparable to $L/2$. In macroscopic boxes ($L \gg \sqrt{4\lambda m \tau}$), changing the global winding number $W$ in `Sector.Z` is topologically suppressed by $\exp(-L^2 / (4\lambda m \tau))$ for any closed-worldline local permutation move; macroscopic winding ergodicity requires open-worldline worm moves.

### 3. On-Device Parallel $O(N M)$ Observables

All four large-$N$ observables run on-device in $O(N M)$ without falling back to serial 1-work-item-per-chain kernels, sharing cell/particle helpers with `HostLoop` so CPU and GPU agree to machine precision:

- **`WindingNumber` and `WindingSuperfluidFraction` (`GlobalWinding`):** `cb_winding_particle_kernel!` (`ndrange = R * N`) accumulates per-particle link displacements and maximum reach in parallel, followed by a 64-lane workgroup reduction `cb_winding_reduce_kernel!` per chain (with exact image-moment fallback when `!images_vanish`).
- **`CentroidVirialEnergy`:** `cb_cv_unwrap_kernel!` unwraps permutation cycles into `o.delta` and computes the cycle kinetic term; `cb_cv_cell_kernel!` (workgroup size 64 with `@localmem Float64 (3, 64)` for external potential gradients) evaluates external and pair virials in parallel across `R * M * ntotal` cells using the per-slice checkerboard cell list; `cb_cv_reduce_kernel!` reduces per chain.
- **`PairCorrelation` $g(r)$:** `cb_gr_tile_kernel!` launches `R * M * gr_tiles` workgroups of 64 lanes, scanning neighbor cells within `k_span = floor(rmax * nc / L) + 1` (clamped to the full box when `2 * k_span + 1 >= nc`) with `q > p` into bank-conflict-free `@localmem Int32 (64, 64)` tiles with zero atomics, followed by `cb_gr_reduce_kernel!` into `o.profile`.

## Measurements on NVIDIA RTX PRO 6000 Blackwell (`scc214`)

Executed on `scc214` (NVIDIA RTX PRO 6000 Blackwell Server Edition, 98 GB VRAM; AMD EPYC 9825; Julia 1.13.2) via `benchmark/gpu_checkerboard_bosons_benchmark.jl --verify --cuda`.

### 1. Exact Backend Verification (`KernelAbstractions.CPU()` vs `CUDABackend()`, 3D $^4\text{He}$, `permute_sweeps = 1`, `permute_slices = 3`)

| Observable | `CPU` | `CUDABackend()` | `rel_diff` |
|---|---:|---:|---:|
| `ThermodynamicEnergy` | 62.974688 | 62.974688 | `4.513e-16` |
| `CentroidVirialEnergy` | 70.685428 | 70.685428 | `8.042e-16` |
| `WindingSuperfluidFraction` | 0.000000 | 0.000000 | `0.000e+00` |
| `PairCorrelation` $g(r)$ (32 bins) | exact match | exact match | `0.000e+00` |

### 2. Bosonic Superfluidity Validation (`CheckerboardEx(CUDABackend())` vs `ThreadedEx`)

| System | Observable | `CheckerboardEx(CUDABackend())` | `ThreadedEx` (`Permute`) | Pull |
|---|---|---:|---:|---:|
| 2D `ContactInteraction` ($N=8, M=8, \beta=2.5, L=4.5$) | `E_thermo` | `0.01508 +- 0.19788` | `0.31281 +- 0.04139` | `-1.47 sigma` |
| 2D `ContactInteraction` ($N=8, M=8, \beta=2.5, L=4.5$) | `rho_s/rho` | `1.08673 +- 0.31170` | `0.87245 +- 0.01001` | `+0.69 sigma` |
| 2D `ContactInteraction` ($N=8, M=8, \beta=2.5, L=4.5$) | `exchange_frac` | `0.84678 +- 0.00717` | `0.82500 +- 0.00172` | `+2.96 sigma` |
| 3D $^4\text{He}$ `AzizPotential` ($N=32, M=10, \beta=0.6, L=19.0$) | `E_thermo` | `49.03367 +- 1.35303` | `44.08574 +- 3.17903` | `+1.43 sigma` |
| 3D $^4\text{He}$ `AzizPotential` ($N=32, M=10, \beta=0.6, L=19.0$) | `E_centroid_vir` | `48.53927 +- 1.85476` | `47.98818 +- 1.71574` | `+0.22 sigma` |
| 3D $^4\text{He}$ `AzizPotential` ($N=32, M=10, \beta=0.6, L=19.0$) | `g(r)` (20 bins) | 20/20 bins within $4\sigma$ | reference | pass |

### 3. Large-$N$ Bosonic Scaling (`permute_sweeps = 1`, `M = 16`, parallel observables every 5 sweeps)

**2D BKT Bosons** (`ContactInteraction(0.4; rmax = 1.2)`, $n = 0.25$, $\beta = 2.0$, $M = 16$; `ThermodynamicEnergy` + `WindingSuperfluidFraction` + `PairCorrelation`):

| $N$ | $R$ | ms/sweep | GPU sw/s | GPU Mbead/s |
|---:|---:|---:|---:|---:|
| 1024 | 1 | 11.73 | 85.22 | 1.40 |
| 1024 | 4 | 13.70 | 291.96 | 4.78 |
| 4096 | 1 | 15.06 | 66.40 | 4.35 |
| 4096 | 4 | 17.29 | 231.39 | 15.16 |
| 16384 | 1 | 28.31 | 35.33 | 9.26 |
| 16384 | 4 | 40.29 | 99.28 | 26.03 |

**3D Bosonic $^4\text{He}$** (`AzizPotential`, `CutoffMode.ShiftedForce`, $\rho = 0.021836\,\text{\AA}^{-3}$, $r_{\mathrm{cut}} = 4.5\,\text{\AA}$, $\beta = 0.6$, $M = 16$; `ThermodynamicEnergy` + `CentroidVirialEnergy` + `WindingSuperfluidFraction` + `PairCorrelation`):

| $N$ | $R$ | ms/sweep | GPU sw/s | GPU Mbead/s |
|---:|---:|---:|---:|---:|
| 1024 | 1 | 74.58 | 13.41 | 0.22 |
| 1024 | 4 | 99.94 | 40.02 | 0.66 |
| 4096 | 1 | 124.26 | 8.05 | 0.53 |
| 4096 | 4 | 160.18 | 24.97 | 1.64 |
| 16384 | 1 | 208.35 | 4.80 | 1.26 |
| 16384 | 4 | 221.46 | 18.06 | 4.73 |

## Alternatives not adopted

- **Pure 1-slice closing-link swap only ($m = 1$):** At $M = 16$ in 3D liquid $^4\text{He}$, $\sqrt{2\lambda\tau} \approx 0.7\,\text{\AA}$ while the atomic core is $2.6\,\text{\AA}$, suppressing 1-slice swap acceptance to $\sim 10^{-8}$. Supporting configurable $m$-slice Lévy-bridge swaps inside the cell (`permute_slices`, with automatic $m$ scaling by cell width) gives $O(10\%)$ exchange acceptance in 3D $^4\text{He}$ while reducing cleanly to the zero-bead-movement closing-link swap at $m = 1$.
- **Global atomics for $g(r)$:** Using `Atomix.@atomic` for `PairCorrelation` histogram bins would add a dependency and introduce atomic contention on dense shells. Tiled `@localmem Int32 (64, 64)` accumulation across `R * M * gr_tiles` workgroups followed by a 64-lane reduction requires zero atomics and produces bit-identical integer counts across CPU and GPU.

## Consequences

- `CheckerboardEx` now supports full bosonic exchange simulations and all four large-$N$ observables (`ThermodynamicEnergy`, `CentroidVirialEnergy`, `WindingNumber`/`WindingSuperfluidFraction`, `PairCorrelation`) natively on GPU up to $N = 16{,}384$ and beyond.
- `test/moves/gpu_checkerboard.jl` verifies argument validation, `HostLoop` vs `KernelAbstractions.CPU()` agreement (`rtol = 1e-12`) across all parallel observables and `m = 1, 3` permutations, and exact finite-$M$ bosonic superfluidity against analytic `free_boson_winding` and `ThreadedEx`.
- `benchmark/gpu_checkerboard_bosons_benchmark.jl` provides a reproducible CUDA verification, bosonic superfluidity validation, and large-$N$ scaling benchmark.
