# 0106: Workgroup-per-chain GPU worm moves (`GrandCanonical` + `CellList`) and warp-parallel Multi-Try Metropolis (`MultiTryDisplace`)

Status: accepted

Follows ADR 0097 (`#258`, GPU worm and `GrandCanonical`), ADR 0099 (`#260`, uncached pairs and storage-generic `CellList` on GPU), and ADR 0103 (`#265`, workgroup-per-chain `lanes_per_chain`) for `#144`.

## Context

ADR 0103 introduced backend-agnostic workgroup-per-chain execution (`KernelEx(backend; lanes_per_chain = W)`) for the three canonical moves (`Displace`, `Reshape`, `Permute`) and `ThermodynamicEnergy`, cutting VRAM and burn-in overhead by 8x to 16x while outperforming 1-thread-per-chain GPU execution and 8-thread CPU execution at large particle numbers. Two gaps remained:

1. **Worm moves and `GrandCanonical` were not yet supported in `move_workgroup_kernel!`.** Calling `KernelEx(backend; lanes_per_chain = W)` with `W > 1` on a worm or `GrandCanonical` workload (`OpenClose`, `AdvanceRecede`, `Swap`) had no `attempt_wg!` methods, and `attempt_wg!` for `Displace` and `Reshape` drew particle/window indices from `s.choices` unconditionally instead of `fixed_particle_number(s) ? s.choices : s.rng`.
2. **Warp-parallel Multi-Try Metropolis (Liu, Liang and Wong 2000; Calderhead 2014).** With `W = 32` lanes cooperating on a single chain, evaluating `K` independent trial displacements in parallel across the warp offers a natural way to raise acceptance rates and step sizes in stiff, dense, or multimodal potentials without breaking single-chain Markovianity or detailed balance.

## Decision

### 1. Workgroup-per-chain worm moves and `GrandCanonical` + `CellList`

- **`GrandCanonical` stream selection in `Displace` and `Reshape`:** `attempt_wg!` for `Displace` and `Reshape` draws particle and window indices from `PIMC.fixed_particle_number(s) ? s.choices : s.rng`, matching `src/moves.jl` and ADR 0097 so `HostLoop`, `W = 1`, and `W > 1` consume identical Philox streams in both ensembles.
- **Shared parallel pair-action helpers in `PIMCKernelAbstractionsExt`:**
  - `wg_window_pair_action!`: lane 1 populates `w.near` via `mark_near!` (using `CellList` when active), then all `W` lanes split the `m * nnear` link-partner loop for `close_worm!`, `insert_worm!`, `advance_worm!`, `advance_tail!`, and `advance_worldline!`, writing `pair_trial` when `pair_cached(s)` holds and propagating `-Inf` exactly through `wg_sum`.
  - `wg_cached_window_action`: all `W` lanes split the existing-link pair sum for `open_worm!`, `remove_worm!`, `recede_worm!`, `recede_tail!`, and `recede_worldline!`. When `pruned(s)` and `!pair_cached(s)`, the window of `1 <= m <= M` links spans at most two distinct particles (`p0` on `j0..M` and `s.next[p0]` on `1..(j0 + m - 1 - M)`), so lane 1 queries `mark_within!` via `CellList` at most twice and all `W` lanes parallelize each particle's `m_part * nnear` loop unconditionally with zero barrier divergence.
- **`attempt_wg!` for `OpenClose`, `AdvanceRecede`, and `Swap`:**
  - `OpenClose` handles all four operations (`open_worm!`, `close_worm!`, and in `GrandCanonical` `insert_worm!`, `remove_worm!`), broadcasting the operation code and scalar indices through workgroup local memory (`iscratch`, `fscratch`) and running `tune!` on lane 1.
  - `AdvanceRecede` handles all six operations (head/tail `advance`/`recede` by `k` links, plus whole-worldline `advance_worldline!` and `recede_worldline!` in `GrandCanonical`).
  - `Swap` parallelizes both the forward and backward candidate log-propagator weights (`wg_max`, `exp`, `wg_sum`) in both the full-$O(N)$ path and the `CellList`-cutoff path (`swap_uses_cutoff`), as well as the `m * nnear` pair-action difference loop.

### 2. Multi-Try Metropolis (`MultiTryDisplace`)

- **Public API:** `MultiTryDisplace(step; trials = 8, weight = 1.0)` is an exported `AbstractMove` with concrete fields `(step::F, trials::Int, weight::Float64, stats::S)` (zero `Union` types, zero extra device arrays). It supports `Canonical` and `GrandCanonical` ensembles, both Z and G sectors, `cache_pairs = true/false`, `CellList`, `HardCorePotential`, `TakahashiImada`, `Chains`/`KernelEx`, and `write_state`/`read_state!`.
- **Exact detailed balance (Liu, Liang and Wong 2000; Calderhead 2014; `docs/derivations.md` §26):**
  1. Pick a particle uniformly and collect its permutation cycle $C$ (probability $|C|/N$).
  2. Draw $K = \text{trials}$ independent displacements $\delta_1, \dots, \delta_K \sim \mathrm{Uniform}([-\Delta, \Delta]^d)$ giving $Y_k = \mathrm{wrap}(X + \delta_k, L)$ with relative weights $w(Y_k) = \exp(\Delta \ln \pi(Y_k))$ ($0$ on `-Inf` hard-core overlap). Select $Y = Y_j$ with probability $w(Y_j) / \sum_{k=1}^K w(Y_k)$ via exact online weighted reservoir sampling in log-space (`logaddexp_exact`, zero `@fastmath`). Reject immediately if all $w(Y_k) = 0$.
  3. Draw $K - 1$ reference displacements $\delta_1^*, \dots, \delta_{K-1}^* \sim \mathrm{Uniform}([-\Delta, \Delta]^d)$ around $Y$, giving $X_m^* = \mathrm{wrap}(Y + \delta_m^*, L)$, and set $X_K^* = X$ ($w(X_K^*) = 1$, $\Delta \ln \pi(X_K^*) = 0$).
  4. Accept $Y$ with probability
     $$A(X \to Y) = \min\left(1, \frac{\sum_{k=1}^K w(Y_k)}{\sum_{m=1}^K w(X_m^*)}\right),$$
     evaluated in log-space as `metropolis(rng, log_sum_y - log_sum_x)`.
- **Warp-parallel GPU evaluation (`attempt_wg!`):**
  - On `KernelEx(backend; lanes_per_chain = W)` with `Primitive()` and `dim <= 3`, batches of `B = min(remaining, W)` trials are evaluated simultaneously by partitioning the `W` lanes into `B` groups of `g = W ÷ B` lanes.
  - Each group computes its trial's potential and pair-action change using register-resident `RegVec3` shifts and a single shared `CellList` query (`mark_within!` with `δ_bound_max`), then reduces all `B` trials in one `@synchronize()` barrier into `trial_lw[1:B]`.
  - Lane 1 draws all shifts and reservoir uniforms in the exact same Philox order as CPU `System`, `HostLoop`, and GPU `W = 1`, ensuring bit-for-bit identical Markov chains on identical seeds.
  - Under `TakahashiImada` (`coupled_forces(s)`) or `dim > 3`, lane 1 falls back cleanly to `PIMC.attempt!(move, s)`.

## Measurements on NVIDIA RTX PRO 6000 Blackwell (`scc214`)

All GPU measurements were run on `scc214` (1x NVIDIA RTX PRO 6000 Blackwell Server Edition, 98 GB VRAM; AMD EPYC 9825, 8 CPU threads for `ThreadedEx`; Julia 1.13.2) via `benchmark/gpu_worm_multitry_benchmark.jl` (`cache_pairs = false`, `ChainLast()`).

### 1. Numerical verification on RTX PRO 6000 (`R = 16`, `cache_pairs = false`)

| Workload | N | `E_host` | `E_1t` | `E_32w` | `rel(1t, 32w)` | `rel(H, 32w)` |
|---|---:|---:|---:|---:|---:|---:|
| GC Worm Contact + CellList | 32 | 407.251276 | 407.474613 | 407.474613 | `1.40e-16` | `5.48e-04`* |
| GC Worm Contact + CellList | 64 | 912.816025 | 912.816025 | 912.816025 | `0.00e+00` | `0.00e+00` |
| `MultiTryDisplace(8)` 3D Aziz He-4 | 32 | 742.165143 | 742.165143 | 742.165143 | `1.69e-15` | `1.69e-15` |
| `MultiTryDisplace(8)` 3D Aziz He-4 | 64 | 1952.486672 | 1952.486672 | 1952.486672 | `4.08e-15` | `4.08e-15` |

*At `N = 32`, `GPU 1t` and `GPU 32w` agree to `1.40e-16`; the single-chain difference against `HostLoop` comes from a 1-ULP difference in `normal(rng)` (`cospi`/`log` between host libm and CUDA libdevice, see `src/random.jl`) crossing one acceptance threshold.

### 2. GrandCanonical Worm + `CellList` scaling (`M = 16`, `dim = 2`, `n = 0.05`, `μ = 0.2`)

| N | mem/ch (KB) | 8t CPU (ksteps/s) | GPU 1t (ksteps/s) | GPU 32w (ksteps/s) | GPU 32w (ns/bead-st) | 32w / 1t | Best GPU / 8t CPU | `<N>` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | 388.0 | 583.1 | **2,129.3** (R=8192) | 1,979.9 (R=1024) | 0.9865 | 0.93x | **3.65x** (1t) | 44.3 |
| 64 | 456.0 | 455.6 | 1,622.1 (R=8192) | **2,116.3** (R=1024) | 0.4614 | **1.30x** | **4.65x** (32w) | 79.8 |
| 128 | 591.7 | 459.6 | 1,284.9 (R=8192) | **1,547.3** (R=1024) | 0.3156 | **1.20x** | **3.37x** (32w) | 144.4 |
| 256 | 863.5 | 349.1 | **906.3** (R=8192) | 866.5 (R=1024) | 0.2818 | 0.96x | **2.60x** (1t) | 272.5 |
| 512 | 1406.7 | 242.4 | **379.2** (R=4096) | 254.3 (R=512) | 0.4800 | 0.67x | **1.56x** (1t) | 527.6 |

Key observations on GrandCanonical Worm + `CellList`:
- At `N = 64` and `N = 128`, `GPU 32w` beats both `GPU 1t` (`1.30x` and `1.20x`) and 8-thread AMD EPYC 9825 CPU (**4.65x** and **3.37x**) while using **8x fewer chains** (`R = 1,024` vs `8,192`), cutting VRAM and thermalisation cost by 8x.
- At `N = 256` and `N = 512`, `CellList` keeps the per-move neighbor count small (~5 to 15 particles) while `OpenClose` and `AdvanceRecede` perform serial `free_walk!`/`levy_bridge!` and `CellList` insertion/removal on lane 1, so `R = 512` workgroups under-utilize the RTX PRO 6000's SMs relative to `GPU 1t` (`R = 4,096..8,192`). Using `R = 2,048` on `32w` or selecting `1t` when `CellList` neighbor counts are small remains best for very sparse short-range worm runs.

### 3. Warp-parallel Multi-Try Metropolis (`MultiTryDisplace`) on RTX PRO 6000 (`GPU 32w`)

**A. Dense 3D liquid He-4 (`AzizPotential`, `N = 64`, `M = 16`, `β = 0.5`, `R = 512`, fixed large `step = 0.8 Å`):**

| Move | K | Proposals/step | acc (%) | ksteps/s | Slowdown vs K=1 | Warp speedup vs serial | Energy (after 400 burn-in) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `Displace` | 1 | 1 | 15.52% | 458.1 | 1.00x | 1.0x | 1107.9 +/- 4.6 |
| `MultiTryDisplace` | 4 | 7 | 27.06% | 274.2 | 1.67x | **4.2x** | 971.1 +/- 4.1 |
| `MultiTryDisplace` | 8 | 15 | 34.44% | 183.4 | 2.50x | **6.0x** | 946.3 +/- 4.1 |
| `MultiTryDisplace` | 16 | 31 | 42.67% | 111.9 | 4.09x | **7.6x** | 919.9 +/- 4.2 |
| `MultiTryDisplace` | 32 | 63 | 49.66% | 62.9 | 7.28x | **8.6x** | 934.7 +/- 3.9 |

**B. Equilibrated 2D `OpticalLattice` + `ContactInteraction` (`N = 8`, `M = 16`, `β = 2.0`, `R = 256`, `therm = 4,000`, `steps = 20,000`, tuned step):**

| Move | K | acc (%) | Tuned step | ksteps/s | `τ_int` | `eff/s` | Energy |
|---|---:|---:|---:|---:|---:|---:|---:|
| `Displace` | 1 | 56.68% | 1.529 | 1,805.3 | 74.64 | 2,418.5 | 11.355 +/- 0.066 |
| `MultiTryDisplace` | 4 | 75.76% | **4.000** (`L/2`) | 858.4 | **56.78** (-24%) | 1,511.8 | 11.414 +/- 0.057 |
| `MultiTryDisplace` | 8 | 82.73% | **4.000** (`L/2`) | 537.5 | 59.73 | 899.9 | 11.341 +/- 0.059 |
| `MultiTryDisplace` | 16 | 87.72% | **4.000** (`L/2`) | 302.8 | 57.41 | 527.5 | 11.387 +/- 0.057 |

Key observations on `MultiTryDisplace`:
- **Warp parallelism:** Evaluating `2K - 1` trial/reference proposals in parallel across the 32 lanes of a warp yields **4.2x to 8.6x** speedup over serial Multi-Try evaluation (e.g. 15 evaluations at `K = 8` cost only `2.50x` a single-try step).
- **Acceptance, step size, and autocorrelation:** At fixed large step in liquid He-4, acceptance rises 3.20x (`15.5%` to `49.7%`) and burn-in relaxes much faster. On the 2D optical lattice, tuned `MultiTryDisplace(trials = 4)` expands the step size from `1.53` to the full half-box `L/2 = 4.00`, cutting `τ_int` by 24% (`74.6` to `56.8`).
- **Efficiency regime:** Because `2K - 1` evaluations still cost `1.67x` to `2.50x` per step at `K = 4..8`, single-try `Displace` retains higher steady-state `eff/s` in moderately stiff regimes where single-try acceptance is already healthy (>30%). `MultiTryDisplace` is intended for severely stiff, dense-core, or deep-lattice regimes where single-try acceptance collapses and larger jumps are needed to decorrelate or escape metastable states.

## Alternatives not adopted

- **Adding a `trials` field to `Displace`:** Would add runtime branching and change the serialization format of `Displace` for all existing callers. Keeping `MultiTryDisplace` as its own concrete `AbstractMove` leaves `Displace` bit-identical and zero-overhead.
- **Allocating per-chain `(dim, K)` shift buffers on `MultiTryDisplace`:** `AbstractMove` constructors do not take `System` (and thus do not know `dim`), and per-chain shift arrays would increase VRAM. Online weighted reservoir sampling on CPU and `@localmem` batched evaluation on GPU require zero extra global memory per chain and work for any `dim` and `K`.
- **CUDA-only warp shuffles:** Portable `@localmem` + `@synchronize()` runs identically on CUDA, AMDGPU, oneAPI, and SPIR-V/PoCL (`KernelAbstractions.CPU()`).

## Consequences

- `KernelEx(backend; lanes_per_chain = W)` now supports the full set of canonical and worm moves (`Displace`, `MultiTryDisplace`, `Reshape`, `Permute`, `OpenClose`, `AdvanceRecede`, `Swap`) in both `Canonical` and `GrandCanonical` ensembles with `CellList` and `cache_pairs = false/true`.
- `test/moves/gpu_worm_warp_multitry.jl` verifies exact numerical agreement (`HostLoop` vs `1t` vs `W`-lane), exact finite-M energy / particle-number / condensate-fraction pulls, `MultiTryDisplace` detailed-balance stationarity, and `state_io` round-trip.
- `benchmark/gpu_worm_multitry_benchmark.jl` provides a reproducible public-API GPU benchmark runner for worm scaling and Multi-Try Metropolis efficiency.
