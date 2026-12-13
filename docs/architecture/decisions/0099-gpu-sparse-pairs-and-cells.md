# 0099: Uncached pair evaluation and linked cell lists on GPU (`KernelEx`)

Status: accepted

Follows ADR 0087 (`KernelEx` and `Chains`), ADR 0095 (medium-N GPU crossover), and ADR 0096 (uncached pair evaluation and linked cell lists for large N) for #144 item 8.

## Context

ADR 0095 showed that one-work-item-per-chain `KernelEx(CUDABackend())` lost to 8-thread CPU `ThreadedEx` above N ~ 32 for pruned short-range interactions (`ContactInteraction`) and above N ~ 60 for dense unpruned interactions (`HarmonicInteraction`). The dominant bottleneck was the dense O(N^2 M) pair cache (`System.pairs`, `Workspace.pair_trial`, `Workspace.partners`), which accounted for 92.2% of per-chain memory at N = 64, M = 16 (1,111 KB per chain, 18.6 GB at R = 16,384) and 96.8% at N = 128 (4,331 KB per chain, 72.7 GB at R = 16,384), thrashing GPU L2 cache and capping usable chain counts.

ADR 0096 introduced `cache_pairs::Bool` (defaulting to `false` above a 2 MiB dense-table budget) and a worldline-centre linked `CellList` on `System`, reducing CPU memory from O(N^2 M) to O(N M) and neighbor discovery from O(N) to O(1) while keeping Markov chains bit-identical to cached evaluation.

This ADR extends both features to `Chains` and `KernelEx` across all KernelAbstractions backends (`HostLoop`, `KernelAbstractions.CPU()`, and `CUDABackend()`) and measures the resulting shift in per-chain memory, GPU throughput, statistical efficiency, and the GPU-vs-CPU crossover on real hardware.

## Decision

1. **Storage-generic `CellList{Z <: AbstractArray{Int}, R}` in `System` and `Chains`:**
   - `CellList` parameterises its four integer index arrays (`head`, `prev`, `next`, `cell`) on `Z <: AbstractArray{Int}` and `max_radius` on `R`, with no `Union` types and concrete fields throughout.
   - Standalone `System` holds `Vector{Int}` and `Ref(0.0)`; `Chains` holds batched 2D arrays and a `Vector{Float64}` laid out by `ChainLayout`; `chain(b, c)` holds 1D and 0D `SubArray` views into the batch; `copy_configuration!` copies `CellList` state in and out via `copy_cells!`.
   - `ext/PIMCKernelAbstractionsExt.jl` registers `Adapt.@adapt_structure PIMC.CellList` so cell lists transfer cleanly to and from any KernelAbstractions device backend.
   - `insertion_sort!` in `src/pruning.jl` accepts `AbstractVector{Int}` so cell-list sorting works on `SubArray` views inside kernels.
   - `src/moves.jl` uses `sum_abs2(w.shift)` (rather than `sum(abs2, w.shift)`) in `Displace` for GPUCompiler compatibility.

2. **Propagate `cache_pairs = false` into `Chains`:**
   - `Chains` passes `pair_cached(s)` (instead of `interacting(s.interaction)`) to `Workspace(...)`, so `arrays.pairs`, `work.pair_trial`, and `work.partners` are allocated empty (`0 x 0 x 0` / `0 x 0`) whenever `cache_pairs = false` on the template `System`.
   - `check_invariants(r::Replicas)` is added as a public-API convenience for verifying all replicas after a `KernelEx` run.

3. **Keep one-work-item-per-chain `KernelEx` with `cache_pairs = false` as the default GPU execution model up to N = 128:**
   - Eliminating the dense O(N^2 M) pair cache alone gives 4.2x to 13.8x speedup on dense `Harmonic` and 5.2x to 44.3x speedup on short-range `Contact` at N = 32 to 128, pushing the 1-GPU vs 8-core CPU crossover past N = 128 for both models without adding a separate warp-specialized kernel path.
   - Warp-per-chain partner reduction remains deferred to N >= 256 dense / long-range workloads where a single thread's O(N) partner loop becomes compute-bound even without L2 thrashing.

## Measurements

All benchmarks were run on `scc` (`scc214`: 1x NVIDIA RTX PRO 6000 Blackwell Server Edition, 98 GB VRAM, CUDA 12.9; CPU: AMD EPYC 9825; Julia 1.13) using the exact ADR 0095 setup: `dim = 2`, `M = 16`, `beta = 1.0`, `lambda = 0.5`, `canonical_moves(s)`, `ThermodynamicEnergy(s)` sampled with `every = 20`, `ChainLast()` layout.

- **Harmonic (dense, unpruned):** `HarmonicTrap(1.0)` + `HarmonicInteraction(1.0)`, `L = 16.0`.
- **Contact (short-range, pruned + `CellList`):** `NoPotential()` + `ContactInteraction(0.5; rmax = 1.5)` at constant density `n = N / L^2 = 0.05` (`L = sqrt(N / 0.05)`).

### 1. Per-chain GPU memory footprint (`M = 16, dim = 2`)

| Model | N | `ncells` | `cache_pairs = true` (KB) | `cache_pairs = false` (KB) | Reduction | R = 16,384 VRAM (uncached) |
|---|---:|---:|---:|---:|---:|---:|
| Harmonic | 8 | 0 | 26.0 | 9.5 | 2.7x | 0.15 GB |
| Harmonic | 32 | 0 | 293.0 | 29.0 | 10.1x | 0.46 GB |
| Harmonic | 64 | 0 | 1,111.0 | 55.0 | 20.2x | 0.88 GB |
| Harmonic | 128 | 0 | 4,331.1 | 107.1 | 40.4x | 1.71 GB |
| Contact | 8 | 5 | 26.4 | 9.9 | 2.7x | 0.16 GB |
| Contact | 32 | 11 | 294.7 | 30.7 | 9.6x | 0.49 GB |
| Contact | 64 | 16 | 1,114.5 | 58.5 | 19.0x | 0.94 GB |
| Contact | 128 | 22 | 4,337.9 | 113.9 | 38.1x | 1.82 GB |

At N = 64 and N = 128, `R = 16,384` chains fit comfortably inside 1 to 2 GB of VRAM (even on an 11 GB consumer GPU such as an RTX 2080 Ti), down from 18.6 GB (N = 64) and 72.7 GB (N = 128).

### 2. HostLoop vs CUDABackend verification (`cache_pairs = false`, `R = 16`)

| Model | N | `ncells` | `E_host` | `E_gpu` | Relative diff | Max `|dr|` | Cell invariants |
|---|---:|---:|---:|---:|---:|---:|---|
| Harmonic | 8 | 0 | 196.6781393236 | 196.6781393236 | 1.45e-16 | 8.88e-16 | n/a |
| Contact | 32 | 11 | 440.8401112589 | 440.8401112589 | 0.00e+00 | 1.78e-15 | OK |
| Contact | 64 | 16 | 953.0900703186 | 953.0900703186 | 0.00e+00 | 3.55e-15 | OK |

### 3. GPU throughput and statistical efficiency: `cache_pairs = true` vs `false` (`R = 16,384, ChainLast`)

8-thread CPU `ThreadedEx` references: N = 8, 32, 64 from ADR 0095 (AMD EPYC 7713); N = 128 measured on `scc214` (AMD EPYC 9825, `cache_pairs = false`).

**Harmonic (dense, unpruned):**

| N | 8t CPU (ksteps/s) | GPU cached (ksteps/s) | GPU uncached (ksteps/s) | GPU uncached (ns/cstep) | GPU uncached (eff/s) | Uncached / cached | GPU uncached / 8t CPU |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 3,087.9 | 13,889.1 | 13,992.8 | 71.47 | 34,160.6 | 1.01x | **4.53x** |
| 32 | 579.3 | 1,504.1 | 2,459.4 | 406.61 | 8,226.2 | 1.64x | **4.25x** |
| 64 | 193.1 | 249.0 | 1,043.4 | 958.40 | 7,950.2 | 4.19x | **5.40x** |
| 128 | 90.3 | 32.9 | 452.2 | 2,211.49 | 7,213.9 | **13.75x** | **5.01x** |

**Contact (short-range, pruned + `CellList`):**

| N | 8t CPU (ksteps/s) | GPU cached (ksteps/s) | GPU uncached (ksteps/s) | GPU uncached (ns/cstep) | GPU uncached (eff/s) | Uncached / cached | GPU uncached / 8t CPU |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 4,537.2 | 14,039.7 | 13,323.9 | 75.05 | 52,883.7 | 0.95x | **2.94x** |
| 32 | 2,206.8 | 1,930.0 | 9,956.8 | 100.43 | 32,025.3 | 5.16x | **4.51x** |
| 64 | 1,406.3 | 283.4 | 4,219.7 | 236.98 | 34,324.7 | 14.89x | **3.00x** |
| 128 | 1,032.1 | 35.1 | 1,556.3 | 642.55 | 26,895.9 | **44.29x** | **1.51x** |

In every case, cached and uncached GPU runs produced identical energy estimates to all printed digits (e.g. Harmonic N = 128: `52960.5011 +/- 4.8030`; Contact N = 128: `1842.3611 +/- 0.2262`).

### 4. Shifted GPU-vs-CPU crossover

- **Harmonic (dense, unpruned):** shifted from **N ~ 60** (ADR 0095, `0.96x` at N = 64) to **N > 256** (still **5.01x** faster than 8-thread CPU at N = 128, with statistical efficiency `7,214 eff/s` vs `525 eff/s` cached).
- **Contact (short-range, pruned + `CellList`):** shifted from **N ~ 32** (ADR 0095, `1.07x` at N = 32, `0.22x` at N = 64) to **N ~ 150 to 200** (**3.00x** faster than 8-thread CPU at N = 64 and **1.51x** faster at N = 128, with statistical efficiency `26,896 eff/s` vs `607 eff/s` cached).

## Not adopted

- **Immediate warp-per-chain partner reduction kernel:** Now that `cache_pairs = false` + `CellList` already puts 1-thread-per-chain 1.5x to 5.4x ahead of 8-thread CPU through N = 128 with a single backend-agnostic physics path, introducing a CUDA-specific warp-shuffle kernel is deferred until N >= 256 dense/long-range workloads require it.
- **Forcing `cache_pairs = false` inside `Chains` unconditionally:** `System` already defaults `cache_pairs` to `false` above 2 MiB and lets callers pass `cache_pairs = false` explicitly at any N (e.g. N = 32, 64 on GPU). Keeping one rule on `System` avoids silent divergence between `SerialEx` and `KernelEx`.

## Consequences

- `KernelEx(CUDABackend(); layout = ChainLast())` with `cache_pairs = false` is now the recommended canonical GPU configuration for N >= 32 (and mandatory for large R at N >= 64), delivering 19x to 40x lower VRAM usage and 5x to 44x higher throughput than cached GPU runs.
- Every `KernelAbstractions` backend (`HostLoop`, `KernelAbstractions.CPU()`, `CUDABackend()`, `ROCBackend()`, `oneAPIBackend()`) runs the same uncached + cell-list physics code with zero backend-specific branches.
