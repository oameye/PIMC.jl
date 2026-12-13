# 0103: Workgroup-per-chain GPU execution (`lanes_per_chain`) and GPU benchmark runner

Status: accepted

Follows ADR 0087 (`KernelEx` and `Chains`), ADR 0095 (parallel scaling regimes), and ADR 0099 (uncached pairs and `CellList` on GPU) for #144.

## Context

ADR 0099 removed the dense $O(N^2 M)$ pair cache on GPU via `cache_pairs = false` and storage-generic `CellList`, pushing one-work-item-per-chain `KernelEx(CUDABackend())` past $N = 128$ against 8-thread CPU execution. At $N \ge 128$ to $512$, however, one-work-item-per-chain still hits three scaling walls:

1. **Serial $O(N)$ / $O(N M)$ move loops and $O(N^2 M)$ energy evaluation per thread.** Each thread evaluates every partner in `Displace`, `Reshape`, and `Permute` (plus $2 N$ forward/backward free-propagator weights in `Permute` and $N(N - 1) M / 2$ pair derivatives in `ThermodynamicEnergy`) sequentially.
2. **GPU L2 cache pressure at large $R$.** Saturating a modern GPU with one thread per chain requires $R = 8{,}192$ to $16{,}384$ chains. At $N = 256$ to $512$ ($213$ to $761$ KB per chain), $R = 16{,}384$ chains exceed GPU L2 capacity by more than an order of magnitude and consume several gigabytes of VRAM.
3. **Thermalisation cost proportional to $R$.** Running 16x more chains than needed multiplies total burn-in work by 16x before any equilibrium samples are collected.

We also needed a reusable, public-API GPU benchmark runner script (`benchmark/gpu_benchmark.jl`) to compare `ThreadedEx` against `KernelEx` across particle counts, caching modes, and workgroup widths.

## Decision

1. **Backend-agnostic workgroup-per-chain execution (`lanes_per_chain` on `KernelEx`):**
   - `KernelEx(backend; layout, shared_choices, lanes_per_chain = 1)` (and the multi-device constructor `MultiKernelEx`) accepts `lanes_per_chain::Integer`, validated at construction to be a power of two in `1..64`. The field is a concrete `Int` (no new type parameter, no `Union` types).
   - When `lanes_per_chain == 1`, `PIMCKernelAbstractionsExt` launches the existing one-work-item-per-chain `move_kernel!` and `observe_kernel!` with zero overhead.
   - When `lanes_per_chain = W > 1`, `PIMCKernelAbstractionsExt` dispatches statically over `W in (2, 4, 8, 16, 32, 64)` to `move_workgroup_kernel!` and `observe_energy_workgroup_kernel!` with `workgroupsize = W` and `ndrange = nchains * W` (one workgroup per chain, `c = @index(Group, Linear)`, `lane = @index(Local, Linear)`).
   - All reductions (`wg_sum`, `wg_max`) use `KernelAbstractions.@localmem` and `@synchronize()` with no vendor-specific intrinsics, so the same kernel compiles and runs on CUDA, AMDGPU, oneAPI, and SPIR-V/PoCL (`KernelAbstractions.CPU()`).

2. **Zero-divergence, race-free workgroup protocol:**
   - Because all `W` lanes in a workgroup belong to the same chain `c`, every lane takes identical control flow and hits every `@synchronize()` unconditionally (no cross-chain barrier deadlock).
   - Lane 1 draws from the chain's `PhiloxStream`s (`s.choices`, `s.rng`), preserving the exact Philox draw order of `HostLoop` and `lanes_per_chain = 1`, and broadcasts move selection and scalar indices through workgroup local memory (`iscratch`, `fscratch`).
   - All `W` lanes split the expensive inner loops:
     - `Displace`: flattened `(k, j)` pair-action loop over `n_cand * M` (both uncached and cached) and cycle-internal pairs.
     - `Reshape`: flattened `(i, k)` pair-action loop over `m * nnear` with a single `wg_sum` reduction per move.
     - `Permute`: parallel $O(N)$ forward and backward `free_log_propagator` loops, parallel `wg_max` and `wg_sum` normalisation, and flattened `(i, k)` pair-action loop over `m * nnear`.
     - `ThermodynamicEnergy`: `observe_energy_workgroup_kernel!` splits the $O(N M)$ kinetic/potential sum and the $O(N^2 M)$ pair-derivative sum across `W` lanes using balanced pairing (`p1 = idx`, `p2 = N - idx` for `idx in lane:W:(N >> 1)`), with all barriers placed unconditionally at top level for SPIR-V/PoCL compatibility.
   - Every move preserves exact `Float64` arithmetic and `-Inf` hard-core propagation with no `@fastmath`.

3. **Reusable GPU benchmark runner (`benchmark/gpu_benchmark.jl`):**
   - Public-API CLI script comparing `ThreadedEx`, 1-thread-per-chain `KernelEx`, and `W`-lane workgroup-per-chain `KernelEx` (plus optional `cache_pairs = true` and `--verify` numerical check) across models (`harmonic`, `contact`) and particle counts `N = 8, 32, 64, 128, 256, 512`, reporting `mem/ch (KB)`, `steps/s`, `ns/cstep`, `ns/bead-step`, `eff/s`, speedup vs CPU, and energy estimates.

## Measurements

All GPU runs were executed on `scc` (`scc214`: 1x NVIDIA RTX PRO 6000 Blackwell Server Edition, 98 GB VRAM, CUDA 12.9; CPU: AMD EPYC 9825, 8 threads for `ThreadedEx`; Julia 1.13.2) via `benchmark/gpu_benchmark.jl` with `dim = 2`, `M = 16`, `beta = 1.0`, `lambda = 0.5`, `canonical_moves(s)`, `ThermodynamicEnergy(s)` sampled every `every = 20` steps (`therm = 300`, `steps = 1000`, `ChainLast()`, `cache_pairs = false`).

- **Harmonic (dense, unpruned):** `HarmonicTrap(1.0)` + `HarmonicInteraction(1.0)`, `L = 16.0`.
- **Contact (short-range, pruned + `CellList`):** `NoPotential()` + `ContactInteraction(0.5; rmax = 1.5)` at constant density `n = N / L^2 = 0.05` (`L = sqrt(N / 0.05)`).

### 1. Numerical verification on RTX PRO 6000 (`R = 16`, `cache_pairs = false`)

Comparing `HostLoop`, 1-thread GPU (`W = 1`), and 32-lane workgroup GPU (`W = 32`) on identical seeds:

| Model | N | `E_host` | `E_1t` | `E_32w` | `rel(1t, 32w)` | `rel(H, 32w)` | Max `|dr|` (`1t` vs `32w`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Harmonic | 32 | 1311.60959737 | 1311.60959737 | 1311.60959737 | 8.67e-16 | 8.67e-16 | 0.00e+00 |
| Harmonic | 64 | 5579.17744572 | 5579.17744572 | 5579.17744572 | 3.26e-16 | 3.26e-16 | 0.00e+00 |
| Harmonic | 128 | 24092.34112236 | 24092.34112236 | 24092.34112236 | 1.25e-14 | 1.24e-14 | 0.00e+00 |
| Contact | 32 | 365.40487309 | 365.40487309 | 365.40487309 | 0.00e+00 | 0.00e+00 | 0.00e+00 |
| Contact | 64 | 844.92021912 | 844.92021912 | 844.92021912 | 0.00e+00 | 0.00e+00 | 0.00e+00 |
| Contact | 128 | 1861.50301257 | 1861.50301257 | 1861.50301257 | 0.00e+00 | 0.00e+00 | 0.00e+00 |

Every chain took identical Monte Carlo decisions (`max |dr| = 0.00e+00`), with energies matching within `1.25e-14` relative difference (from tree-reduction summation order in `ThermodynamicEnergy`).

### 2. Harmonic (dense, unpruned): 8t CPU vs GPU 1t vs GPU 16w vs GPU 32w

GPU 1t uses `R = 16,384` (`R = 8,192` at `N = 512`); GPU 16w and 32w use `R = 1,024` (8x to 16x less VRAM and thermalisation work).

| N | mem/ch (KB) | 8t CPU (ksteps/s) | GPU 1t (ksteps/s) | GPU 16w (ksteps/s) | GPU 32w (ksteps/s) | GPU 32w (ns/bead-st) | 32w / 1t | 32w / 8t CPU |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | 30.5 | 718.7 | 2,030.3 (2.83x) | 3,174.1 (4.42x) | **3,571.6** | 0.5468 | **1.76x** | **4.97x** |
| 64 | 56.5 | 379.7 | 486.4 (1.28x) | 1,104.4 (2.91x) | **1,255.8** | 0.7776 | **2.58x** | **3.31x** |
| 128 | 108.6 | 120.3 | 155.3 (1.29x) | 431.5 (3.59x) | **504.6** | 0.9677 | **3.25x** | **4.20x** |
| 256 | 212.7 | 69.7 | 58.3 (0.84x) | 156.6 (2.25x) | **205.5** | 1.1882 | **3.52x** | **2.95x** |
| 512 | 421.0 | 21.0 | 21.6 (1.03x) | 81.2 (3.87x) | **148.1** | 0.8245 | **6.87x** | **7.06x** |

On dense `Harmonic`, `lanes_per_chain = 32` outperforms `lanes_per_chain = 1` across the entire range `N = 32..512` (1.76x to 6.87x faster) and beats 8-thread AMD EPYC 9825 CPU by 3.0x to 7.1x while keeping `ns/bead-step` nearly flat (`0.55` to `1.19 ns/bead-step`). Without workgroup parallelism, `observe_kernel!` (`ThermodynamicEnergy`, $O(N^2 M)$) and the $O(N M)$ partner loops caused 1-thread GPU to fall behind 8-thread CPU at `N = 256` (`0.84x`); `lanes_per_chain = 32` recovers **2.95x** at `N = 256` and **7.06x** at `N = 512`.

### 3. Contact (short-range, pruned + `CellList`): 8t CPU vs GPU 1t vs GPU 16w vs GPU 32w

| N | mem/ch (KB) | 8t CPU (ksteps/s) | GPU 1t (ksteps/s) | GPU 16w (ksteps/s) | GPU 32w (ksteps/s) | GPU best (ns/bead-st) | 32w / 1t | Best GPU / 8t CPU |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | 344.8 | 3,633.6 | **12,139.4** (3.34x) | 4,029.0 (1.11x) | 5,477.5 (1.51x) | 0.1609 (1t) | 0.45x | **3.34x** (1t) |
| 64 | 372.6 | 1,688.4 | **7,711.1** (4.57x) | 2,834.3 (1.68x) | 3,191.9 (1.89x) | 0.1266 (1t) | 0.41x | **4.57x** (1t) |
| 128 | 428.0 | 1,016.7 | **3,996.5** (3.93x) | 2,026.7 (1.99x) | 2,499.8 (2.46x) | 0.1222 (1t) | 0.63x | **3.93x** (1t) |
| 256 | 539.3 | 363.4 | 1,038.1 (2.86x) | 808.5 (2.22x) | **1,120.2** (3.08x) | 0.2180 (32w) | **1.08x** | **3.08x** (32w) |
| 512 | 761.4 | 199.1 | 389.8 (1.96x) | 388.3 (1.95x) | **570.4** (2.87x) | 0.2140 (32w) | **1.46x** | **2.87x** (32w) |

### 4. Recommended GPU crossover guide

- **Dense / long-range interactions (unpruned):**
  - `N < 32`: `lanes_per_chain = 1` with large `R` (`4,096` to `10^5`).
  - `N >= 32`: `lanes_per_chain = 32` (`R = 512` to `2,048`) with `cache_pairs = false` and `ChainLast()`. Delivers 1.8x to 6.9x higher throughput than 1-thread-per-chain with 8x to 16x lower VRAM and thermalisation overhead.
- **Short-range interactions (pruned + `CellList`):**
  - `N <= 128`: `lanes_per_chain = 1` (`R = 8,192` to `16,384`) with `cache_pairs = false` and `ChainLast()`. Because `CellList` keeps the neighbor count small (~5 to 15 particles), 1-thread-per-chain stays 1.6x to 2.4x faster than 32-lane workgroups.
  - `N >= 256`: `lanes_per_chain = 32` (`R = 1,024` to `2,048`) overtakes 1-thread-per-chain (1.08x at `N = 256`, 1.46x at `N = 512`, 2.87x to 3.08x over 8-thread CPU) as `Permute` weight loops, `ThermodynamicEnergy` pair screening, and L2 working-set size dominate.

## Not adopted

- **CUDA-specific `shfl_down_sync` warp intrinsics:** Would tie the workgroup-per-chain path to CUDA.jl alone. Portable `KernelAbstractions.@localmem` + `@synchronize()` achieves 1.8x to 6.9x speedups on Blackwell while compiling and passing tests identically on SPIR-V/PoCL (`KernelAbstractions.CPU()`), AMDGPU, and oneAPI.
- **Multiple chains per workgroup:** Sharing a workgroup across distinct chains risks barrier deadlock whenever one chain takes an early-exit branch (such as `n2 == n1` in `Permute`) while another does not. One workgroup per chain (`workgroupsize = W`) guarantees uniform control flow across every lane.
- **Automatic silent switching of `lanes_per_chain`:** Keeping `lanes_per_chain` explicit on `KernelEx` (default `1`) makes the execution model transparent and predictable, consistent with `layout` and `shared_choices`.

## Consequences

- `KernelEx(backend; layout = ChainLast(), lanes_per_chain = 32)` with `cache_pairs = false` extends single-GPU speedups over 8-thread CPU out to `N = 512` for both dense (`7.06x`) and short-range (`2.87x`) bosonic systems, using under 1 GB of VRAM at `R = 1,024`.
- `test/moves/gpu_warp_per_chain.jl` verifies `lanes_per_chain` argument validation, numerical agreement against `HostLoop` and `lanes_per_chain = 1` across cached/uncached Harmonic, Contact + `CellList`, HardCore (`-Inf` rejection), `TakahashiImada`, and exact finite-M boson energy on `KernelAbstractions.CPU()`.
- `benchmark/gpu_benchmark.jl` provides a reusable CLI runner for tracking GPU vs CPU throughput and numerical verification across backends.
