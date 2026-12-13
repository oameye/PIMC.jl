# 0095: Parallel scaling regimes, medium-N GPU crossover, FP32 pruning, and warp reduction

Status: accepted

Follows ADR 0086 (`Replicas` and executors) and ADR 0087 (`KernelEx` and `Chains`) for #144 item 8.

## Context

ADR 0087 established that `KernelEx(CUDABackend())` with one work-item per chain speeds up small bosonic systems (N = 2 to 8) by an order of magnitude over CPU threads while keeping a single implementation of the physics in double precision. Three open questions remained before extending the GPU path further:

1. **Medium-N crossover.** At what particle number N does one-work-item-per-chain stop beating multi-threaded CPU execution (`ThreadedEx`), and what drives the crossover (per-chain memory footprint, L2 cache pressure, serial O(N) partner loops, or warp divergence)?
2. **FP32 bounding-sphere pruning.** Consumer and workstation GPUs execute `Float32` arithmetic and `sqrt` 32 to 64 times faster than `Float64`. Does moving `apart`, `mark_within!`, and `window_radius` in `src/pruning.jl` to conservative `Float32` screening (with exact `Float64` action and acceptance ratios unchanged) produce a meaningful speedup on short-range interactions?
3. **One-warp-per-chain partner reduction.** When N grows large enough that one-thread-per-chain loses to CPU threads, how much does splitting the O(N) partner loop `pair_sum_trial!` across 32 warp lanes with `shfl_down_sync` recover, and what prerequisites (such as cell lists, #46/#122) must land first?

Every decision below is based on timed runs on `scc` (CPU: AMD EPYC 7713 64-Core, Julia 1.13.2; GPU: NVIDIA RTX PRO 6000 Blackwell Server Edition, 98 GB VRAM, sm_120, CUDA 12.9).

## Decision

1. **Keep one-work-item-per-chain `KernelEx` scoped to small and medium N (N <= 32 for pruned short-range interactions, N <= 60 for dense unpruned interactions), and prefer `ChainLast()` for N >= 8.**
   Above those crossovers, 8 CPU threads with `ThreadedEx()` match or beat a 98 GB RTX PRO 6000 Blackwell running 16,384 chains, because the `pairs` (`N x N x M`) and `pair_trial` (`N x M x N`) caches grow as O(N^2 M) (1.11 MB per chain at N = 64, M = 16, 92.2% of total chain memory), thrashing the GPU L2 cache and capping useful chain counts.

2. **Reject FP32 bounding-sphere pruning in `src/pruning.jl`.**
   Conservative `Float32` screening (using `nextfloat` and a `1e-5` relative plus `8 eps(L32)` absolute margin so zero interacting pairs are falsely pruned) produced zero statistical bias (energies matched `Float64` pruning to all 5 printed digits across all 6 benchmarks), but gave only 0.0% to 3.3% wall-time speedup on `ContactInteraction` and `HardCorePotential` at N = 16, 32, 64. Memory traffic on `pairs`/`pair_trial`, bead reads, and `Float64` pair action evaluations dominate; the added precision-management complexity is not justified.

3. **Defer one-warp-per-chain partner reduction until the O(N^2 M) pair cache wall is removed.**
   A standalone 32-lane warp-shuffle prototype of `pair_sum_trial!` in exact `Float64` matches the serial loop to `<= 1.36e-12` and beats 1-thread-per-chain at equal total GPU threads starting at N = 32 (1.01x at N = 32, 1.58x at N = 64, 1.76x at N = 128, 1.85x at N = 256) and by 28x to 31x at equal chain count (R = 1024), while cutting VRAM and thermalisation cost by 32x. However:
   - For **short-range interactions**, cell lists (#46/#122) shrink the near list from O(N) to O(1) (~10 to 20 neighbors, smaller than warp width 32) and eliminate the dense `N x N x M` `pairs` table. Cell lists must land before considering warp-level reductions for short-range physics.
   - For **dense / long-range interactions** at N >= 64, warp-per-chain is the right GPU kernel architecture, but only after replacing or shrinking the O(N^2 M) `pairs` and `pair_trial` storage (for canonical moves, `pair_trial` needs at most `N x M x 2`, not `N x M x N`).

## Measurements

All benchmarks use `dim = 2`, `M = 16`, `beta = 1.0`, `lambda = 0.5`, `canonical_moves(s)`, and `ThermodynamicEnergy(s)` sampled with `every = 20`.

- **Harmonic model (unpruned, dense O(N) partner loop):** `HarmonicTrap(1.0)` + `HarmonicInteraction(1.0)`, `L = 16.0`.
- **Contact model (pruned, short-range):** `NoPotential()` + `ContactInteraction(0.5; rmax = 1.5)` at constant density `n = N / L^2 = 0.05` (`L = sqrt(N / 0.05)`).

### 1. Per-chain memory footprint (`M = 16, dim = 2`)

| N | Total / chain | `pairs` (`N x N x M`) | `pair_trial` (`N x M x N`) | `r` (`2 x M x N`) | `pairs` + `pair_trial` share | Max R in 11 GB | Max R in 98 GB |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 5.6 KB | 512 B | 512 B | 512 B | 17.8% | ~1.9M | ~17M |
| 8 | 26.0 KB | 8.0 KB | 8.0 KB | 2.0 KB | 61.6% | ~420k | ~3.7M |
| 32 | 293.0 KB | 128.0 KB | 128.0 KB | 8.0 KB | 87.4% | ~37k | ~330k |
| 64 | 1,111.0 KB | 512.0 KB | 512.0 KB | 16.0 KB | 92.2% | ~9.9k | ~88k |

At N = 64, `R = 16,384` chains requires 18.6 GB of device memory (exceeding an 11 GB consumer GPU such as RTX 2080 Ti) and blows out GPU L2 cache on Blackwell.

### 2. Study 1: Medium-N scaling (CPU `SerialEx`/`ThreadedEx` vs GPU `KernelEx`)

CPU reference: AMD EPYC 7713 (`scc206`), `SerialEx()` (1 thread) and `ThreadedEx()` (8 threads, 8 replicas).
GPU: 1x NVIDIA RTX PRO 6000 Blackwell (`scc214`), `KernelEx(CUDABackend())`, best of `ChainFirst` and `ChainLast` across `R in {256, 1024, 4096, 16384}`.

**Harmonic (dense, unpruned):**

| N | SerialEx (1t) ksteps/s | ThreadedEx (8t) ksteps/s | 1-GPU peak ksteps/s (best R, layout) | 1-GPU ns/cstep | 1-GPU eff/s | Speedup vs 8t CPU | Speedup vs 1t CPU |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 2,216.3 | 10,033.2 | 104,226.8 (`16384, ChainLast`) | 9.59 | 1,557,773 | **10.39x** | 47.0x |
| 8 | 657.0 | 3,087.9 | 14,288.7 (`16384, ChainLast`) | 69.99 | 87,466 | **4.63x** | 21.7x |
| 32 | 122.8 | 579.3 | 1,251.3 (`16384, ChainLast`) | 799.17 | 4,185 | **2.16x** | 10.2x |
| 64 | 43.3 | 193.1 | 184.9 (`16384, ChainLast`) | 5,409.80 | 1,409 | **0.96x** | 4.27x |

**Contact (short-range, pruned):**

| N | SerialEx (1t) ksteps/s | ThreadedEx (8t) ksteps/s | 1-GPU peak ksteps/s (best R, layout) | 1-GPU ns/cstep | 1-GPU eff/s | Speedup vs 8t CPU | Speedup vs 1t CPU |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 1,617.5 | 7,360.5 | 53,202.9 (`16384, ChainLast`) | 18.80 | 938,923 | **7.23x** | 32.9x |
| 8 | 873.6 | 4,537.2 | 15,363.7 (`16384, ChainLast`) | 65.09 | 99,649 | **3.39x** | 17.6x |
| 32 | 471.1 | 2,206.8 | 2,359.0 (`16384, ChainLast`) | 423.90 | 7,588 | **1.07x** | 5.01x |
| 64 | 292.0 | 1,406.3 | 304.1 (`4096, ChainLast`) | 3,288.35 | 2,475 | **0.22x** | 1.04x |

**Layout comparison (`ChainLast` / `ChainFirst` throughput ratio):**

| Model | N = 2 (R=4096 / 16384) | N = 8 (R=4096 / 16384) | N = 32 (R=4096 / 16384) | N = 64 (R=4096 / 16384) |
|---|---:|---:|---:|---:|
| Harmonic | 0.97x / 1.38x | 1.16x / 1.27x | 1.38x / 1.43x | **2.51x** / 1.44x |
| Contact | 1.00x / 1.05x | 1.09x / 1.17x | 1.82x / 1.70x | **2.86x** / 1.58x |

**Why the crossover happens at N ~ 60 (Harmonic) and N ~ 32 (Contact):**
1. **O(N^2 M) memory wall and L2 thrashing.** Moving from N = 32 to N = 64 quadruples `pairs` + `pair_trial` from 256 KB to 1,024 KB per chain. On Harmonic at N = 64, increasing R 4x from 4,096 to 16,384 adds only 7% throughput (172.5 to 184.9 ksteps/s); on Contact at N = 64, R = 16,384 (214.0 ksteps/s) is actually slower than R = 4,096 (304.1 ksteps/s).
2. **Warp divergence on pruned near lists.** On CPU, `Contact` pruning skips ~85% of pairs cleanly, keeping 8-thread CPU throughput 7.3x higher than Harmonic at N = 64 (1,406 vs 193 ksteps/s). On GPU, different chains in a warp have different `nnear` lengths and different partner indices `q = near[k]`, so the warp executes the union of all 32 chains' neighbor lists while still paying the full dense `pairs` memory footprint.
3. **Serial O(N) partner loop per thread.** Each GPU thread steps through `q in 1:N` serially at ~1/64 FP64-to-FP32 throughput ratio, whereas a CPU core executes the same loop out-of-order with its L1/L2 cache holding the entire single-chain `pairs` table.

**Multi-GPU (`KernelEx(CUDABackend(), CUDA.device!, [0, 1])`, Harmonic):**
Strong-scaling a fixed R across 2 Blackwell GPUs gave 102.39M vs 75.45M steps/s (1.36x) at N = 2, R = 16,384 (`ChainFirst`), 15.06M vs 14.29M (1.05x) at N = 8, R = 16,384, 558.6k vs 598.5k (0.93x) at N = 32, R = 4,096, and 198.1k vs 172.5k (1.15x) at N = 64, R = 4,096. Because halving R per GPU underfills a 98 GB Blackwell, multi-GPU `KernelEx` is a **weak-scaling** mechanism (keep R >= 16,384 per GPU to double aggregate throughput or VRAM capacity).

### 3. Study 2: FP32 bounding-sphere pruning vs exact FP64 pruning

Measured on 1x NVIDIA RTX PRO 6000 Blackwell (`ChainLast`, exact `Float64` action and acceptance in both variants):

| Interaction | N | R | FP64 pruning (ns/cstep) | FP32 pruning (ns/cstep) | Speedup | Energy FP64 | Energy FP32 |
|---|---:|---:|---:|---:|---:|---:|---:|
| `ContactInteraction(0.5; rmax=1.5)` | 16 | 4096 | 277.22 | 273.92 | +1.2% | 24.12876(1369) | 24.12876(1369) |
| `ContactInteraction(0.5; rmax=1.5)` | 32 | 4096 | 558.47 | 558.46 | +0.0% | 115.54025(4759) | 115.54025(4759) |
| `ContactInteraction(0.5; rmax=1.5)` | 64 | 2048 | 2,376.77 | 2,371.15 | +0.2% | 593.03197(14817) | 593.03197(14817) |
| `HardCorePotential(0.25; rmax=1.5)` | 16 | 4096 | 316.63 | 314.73 | +0.6% | 27.45942(1505) | 27.45942(1505) |
| `HardCorePotential(0.25; rmax=1.5)` | 32 | 4096 | 612.12 | 612.30 | -0.03% | 133.84176(5422) | 133.84176(5422) |
| `HardCorePotential(0.25; rmax=1.5)` | 64 | 2048 | 2,541.36 | 2,460.55 | +3.3% | 640.25798(14024) | 640.25798(14024) |

Verdict: **rejected**. Gain is <= 3.3% (below the 10% bar), while energies are identical to every printed digit.

### 4. Study 3: One-warp-per-chain partner reduction prototype

Standalone CUDA.jl kernel benchmark on RTX PRO 6000 Blackwell computing `pair_sum_trial!` (`M = 16`, `m = 4` links, `dim = 2`, exact `Float64`, writing `pair_trial[q, i, c]` and reducing across 32 lanes via `CUDA.shfl_down_sync` + broadcast):

| N | Max abs diff | Same R = 1024: 1-thread (M/s) | Same R = 1024: 1-warp (M/s) | Warp speedup (same R) | Equal threads (T = 32,768): 1-thread (M/s) | Equal threads: 1-warp (M/s) | Ratio (eq. threads) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | 8.53e-14 | 1.62 | 142.20 | 87.5x | 140.58 | 142.20 | **1.01x** |
| 64 | 1.71e-13 | 2.95 | 81.67 | 27.7x | 51.82 | 81.67 | **1.58x** |
| 128 | 4.55e-13 | 1.48 | 43.99 | 29.8x | 25.00 | 43.99 | **1.76x** |
| 256 | 1.36e-12 | 0.74 | 22.76 | 30.8x | 12.30 | 22.76 | **1.85x** |

Even at equal total GPU threads, 1-warp-per-chain wins for N >= 64 (1.58x to 1.85x) because 32 lanes read contiguous partners `q = 1..32` of the same chain with 32x smaller L2 working set. However, adopting it in `PIMC.jl` is deferred until O(N^2 M) pair storage is reduced and cell lists (#46/#122) are in place.

## Parallelization regime guide

| Mechanism | Scaling axis | Target N (M = 16) | Measured / expected throughput vs 8t CPU | Best use case |
|---|---|---|---|---|
| `SerialEx` | 1 chain, 1 core | Any N | 0.20x to 0.22x (1-core baseline) | Debugging, golden tests, quick local checks |
| `ThreadedEx` | R = T independent chains on 1 node | N >= 32 (pruned), N >= 64 (dense), or worm/G-sector | 1.0x (reference: 10.0M to 193k steps/s Harmonic; 7.4M to 1.4M Contact) | General-purpose CPU production, medium/large N, grand-canonical worm runs |
| `DistributedEx` (#144) | R chains across cluster nodes | Medium/large N, parameter scans | Scales linearly with nodes (~N_nodes x) | Multi-node CPU ensembles when N exceeds GPU crossover or worm moves are needed |
| `KernelEx` (1 GPU) | R = 4,096 to 10^6 canonical chains | N <= 32 (pruned), N <= 60 (dense) | **10.4x** (N=2), **4.6x** (N=8), **2.2x** (N=32 Harmonic), **0.96x** (N=64 Harmonic), **0.22x** (N=64 Contact) | High-precision canonical statistics, parameter sweeps, small-to-medium N |
| `KernelEx` (2+ GPUs) | Weak scaling: R >= 16k per GPU | N <= 32 (pruned), N <= 60 (dense) | Near-linear in GPU count when each GPU stays saturated; 1.05x to 1.36x strong-scaling fixed R | Ultra-high sample counts or VRAM-bound batches requiring >1 GPU's memory |
| `NRPT` (#144) | Coupled temperature ladder (non-reversible swaps) | Any N with metastability / slow mixing | Wall time dominated by reduced autocorrelation `tau_int`, not raw steps/s | Superfluid/solid transitions, multimodal energy landscapes, low-T sampling |
| `PA` (#144) | Population annealing over beta schedule | Small/medium N (GPU-friendly) or multi-node CPU | Embarrassingly parallel between resampling steps; eliminates burn-in bias via weights | Free-energy differences, rugged landscapes, massively parallel GPU ensembles |

## Consequences

- No changes to `src/pruning.jl` or `ext/PIMCKernelAbstractionsExt.jl`: `Float64` pruning and one-work-item-per-chain `KernelEx` remain the canonical implementations.
- Users and future benchmarks have a measured rule of thumb: use `KernelEx(CUDABackend(); layout = ChainLast())` for canonical runs with N <= 32 (pruned) or N <= 60 (dense) and R >= 4,096; switch to `ThreadedEx()` / `DistributedEx()` above those crossovers or whenever worm moves are required.
- Future GPU work for N >= 64 has a clear dependency order: (1) cell lists (#46/#122) for short-range interactions, (2) shrinking `pair_trial` from `N x M x N` to `N x M x 2` (or dropping dense `pairs` cache on GPU), and (3) a warp-parallel `pair_sum` reduction for dense/long-range interactions.
