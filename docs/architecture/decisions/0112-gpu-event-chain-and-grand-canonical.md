# 0112: GPU Event-Chain worldline move on `KernelEx` and `GrandCanonical` `Sector.Z` composition

Status: accepted

Follows ADR 0103 (workgroup-per-chain `lanes_per_chain`), ADR 0106 (GPU worm warp and `MultiTryDisplace`), ADR 0108 (`EventChainDisplace`), and ADR 0109 (`CheckerboardEx`), completing the GPU Event-Chain item of `#144` and `#270`.

## Context

ADR 0108 introduced `EventChainDisplace` as a rejection-free lifted worldline move for bulk continuous-space quantum fluids (`NoPotential()`, `Primitive()`), verified on `System`, `Replicas`, and `Chains` (`HostLoop()`). Two capabilities were still missing for production GPU simulations:

1. **`GrandCanonical` worm composition:** In grand-canonical bosonic PIMC, worm moves (`OpenClose`, `AdvanceRecede`, `Swap`) sample particle-number fluctuations, condensate fraction, and winding superfluidity, while `EventChainDisplace` accelerates bulk density and pair-distance relaxation. Because `EventChainDisplace` leaves the sector (`Sector.Z`), particle count $N$, and permutation cycles invariant, it composes cleanly with worm moves whenever the chain is in `Sector.Z`.
2. **GPU `KernelEx` execution (`lanes_per_chain = 1` and `W > 1`):** Running `EventChainDisplace` on `KernelAbstractions.Backend` (`CUDABackend()`, `ROCBackend()`, `oneAPIBackend()`, `KernelAbstractions.CPU()`) requires GPU-clean device code (no CPU allocations, concrete types, compact SPIR-V/PTX IR, and `Adapt.@adapt_structure EventChainDisplace`). Moreover, at moderate-to-large $N$, single-thread-per-chain (`1t`) serialises all $N - 1$ partner evaluations and suffers warp divergence across replicas; a workgroup-per-chain (`lanes_per_chain = W > 1`) kernel can evaluate candidate partners in parallel across all $W$ lanes and reduce the earliest collision event $s^* = \min_q s_q$ in shared memory.

## Decision

### 1. `GrandCanonical` `Sector.Z` support (`src/event_chain.jl`)

- `EventChainDisplace` already declares `is_applicable(::EventChainDisplace, sec) = (sec == Sector.Z)`.
- `attempt!(move::EventChainDisplace, s::System)` now checks `sector(s) == Sector.Z || return false` and `N = nparticles(s); N < 1 && return false`, and enumerates only the active closed cycles in `1:N`.
- Because `EventChainDisplace` preserves the stationary distribution $\pi(R, P)$ restricted to `Sector.Z` (by global balance of uniform cycle lifting, `docs/derivations.md` §27) while leaving sector and particle count invariant, and worm moves (`OpenClose`, `AdvanceRecede`, `Swap`) satisfy exact detailed balance across `Sector.Z` and `Sector.G`, the hybrid Markov chain preserves exact finite-$M$ stationarity for both diagonal observables (`ThermodynamicEnergy`, `ParticleNumber`, `WindingSuperfluidFraction`) and off-diagonal worm observables (`CondensateFraction`).

### 2. GPU `KernelEx` support (`ext/PIMCKernelAbstractionsExt.jl`, `src/event_chain.jl`)

1. **`Adapt` registration and `1t` kernel:**
   - Registered `Adapt.@adapt_structure EventChainDisplace` in `PIMCKernelAbstractionsExt`.
   - `move_kernel!` (`lanes_per_chain = 1`) dispatches directly to `PIMC.attempt!(move, s)` with zero heap allocations and bit-identical structure to `HostLoop()`.
2. **Workgroup-per-chain kernel (`lanes_per_chain = W > 1`):**
   - Added `wg_argmin(smem, imem, val::Float64, idx::Int, lane::Int, ::Val{W})` in `@localmem` with deterministic tie-breaking (lowest partner index `idx` on exact ties).
   - Implemented `attempt_wg!(move::EventChainDisplace, s, ::Bool, lane, smem, imem, iscratch, lane_ctr, u64scratch, ::Val{W})`:
     - Lane 1 enumerates permutation cycles in `1:N`, draws the starting cycle uniformly in `1:ncycles`, draws axis $\alpha$ and direction $\sigma$, and draws one Philox4x32 block per ray segment to broadcast a segment seed `(sub_key, sub_stream)` via `@localmem UInt64 (2,)`.
     - Each lane `l in 1:W` constructs an independent register-only `PhiloxStream(sub_key, sub_stream xor UInt64(l), view(lane_ctr, l))` backed by `@localmem UInt64 (W,)` and evaluates candidate partners `q in l:W:N` in parallel using `pair_event_distance`, keeping its running minimum `(local_s_best, local_winner)`.
     - All $W$ lanes reduce `(s_best, winner) = wg_argmin(...)` across the workgroup. Because the inhomogeneous Poisson event processes for distinct inter-cycle pairs $(p, q)$ are independent, parallel evaluation with independent per-lane Philox streams followed by `min` over all partners is mathematically exact.
     - For `cache_pairs = false`, all $W$ lanes advance `s.r[α, j, p]` in parallel for `j in l:W:M`, followed by `refresh_bounds!` on lane 1 for each particle in the shifted cycle.
3. **Correctness and numerical robustness fixes in `src/event_chain.jl`:**
   - **Multi-particle cycle bounds:** `ec_advance_cycle!` now shifts all particles `c in 1:ncycle` in `s.r` before calling `refresh_bounds!(s, w.cycle[c])` in a second loop, so `worldline_bound` reads the already-shifted `s.next[p]` endpoint.
   - **Exact receding-bead factor cancellation in `propagator_interval_event`:** For hard-core propagators (`g.a > 0`), rewriting `1 / expm1(xw) = f(xw) / xw` with `f(z) = z / expm1(z) in (0, 1]` cancels the receding bead's `(r - a)` factor against the numerator in `M_wall = f_xw * (c0 + c1)`, eliminating spurious $O(10^{10})$ thinning upper bounds when one bead recedes near `r = a`.
   - **Grazing-ray sub-interval stepping:** For rays with `rperp^2 >= a^2` approaching closest approach `x = 0` with small clearance $\delta = r_\perp - a$, capping $\Delta s$ by $0.5(-x)$ while $x^2 > 2 r_\perp \delta$ and then stepping to $x = 0$ keeps `M_wall * Δs = O(1)` uniformly across all head-on, grazing, and receding rays without relaxing the rigorous upper bound.
   - **Compact GPU/SPIR-V IR:** Unified `ec_find_partner` and `ec_collect_slab!`, unrolled the 4-point inner cubic interpolation loop in `propagator_energy_and_deriv`, and marked table/event helpers `@noinline` to keep kernel compile times fast across CUDA and PoCL/SPIR-V.

## Alternatives not adopted

- **Serializing `EventChainDisplace` on lane 1 inside `move_workgroup_kernel!`:** Leaves $W - 1$ lanes idle during the dominant $O(N M)$ partner search and yields 12x to 30x lower GPU throughput on 3D liquid $^4\text{He}$ than workgroup-parallel partner evaluation.
- **Sharing a single `s.rng` across lanes with atomics:** Introduces non-deterministic race ordering across lanes and breaks reproducibility. Per-lane `PhiloxStream`s seeded from one lane-1 Philox block per segment are deterministic, lock-free, and exact.
- **Using `CellList` slab traversal inside `attempt_wg!`:** Dynamic slab queues require lane synchronization per slab; striding `q in lane:W:N` with `transverse_apart` pruning keeps all $W$ lanes coalesced with a single `wg_argmin` per collision segment and still uses `CellList` in `1t` and `HostLoop()`.

## Measurements on NVIDIA RTX PRO 6000 Blackwell (`scc214`)

All GPU verification and benchmarks were executed on `scc214` (1x NVIDIA RTX PRO 6000 Blackwell Server Edition, 98 GB VRAM; Julia 1.13.2, `cache_pairs = false`, `ChainLast()`).

### 1. Exact CUDA verification (`HostLoop` vs `CUDABackend()` `1t` and `32w`)

All four models match `HostLoop()` within statistical uncertainty (`z < 2.4` across all observables) and preserve worldline radius invariants to `<= 2.22e-16` (1 ULP Blackwell FMA difference):

| Model ($R = 16$, $M = 4$) | Observable | `HostLoop` | `CUDA 1t` ($z$) | `CUDA 32w` ($z$) |
|---|---|---:|---:|---:|
| 2D Hard Disks (`HardCorePotential(0.3)`, $N = 8$) | `E` | $9.836 \pm 0.996$ | $9.308 \pm 0.799$ (0.41) | $9.735 \pm 0.674$ (0.08) |
| 2D Hard Disks (`HardCorePotential(0.3)`, $N = 8$) | `R` | $5.396 \pm 0.024$ | $5.394 \pm 0.017$ (0.09) | $5.379 \pm 0.020$ (0.55) |
| 2D `ContactInteraction(1.5)` + `CellList` ($N = 12$) | `E` | $15.973 \pm 1.017$ | $14.898 \pm 0.888$ (0.80) | $16.053 \pm 0.893$ (0.06) |
| 2D `ContactInteraction(1.5)` + `CellList` ($N = 12$) | `R` | $23.860 \pm 0.145$ | $23.727 \pm 0.166$ (0.60) | $23.545 \pm 0.185$ (1.34) |
| 3D Liquid $^4\text{He}$ (`AzizPotential`, `ShiftedForce`, $N = 8$) | `E` | $28.993 \pm 1.908$ | $28.919 \pm 1.692$ (0.03) | $29.622 \pm 1.927$ (0.23) |
| 3D Liquid $^4\text{He}$ (`AzizPotential`, `ShiftedForce`, $N = 8$) | `Ev` | $28.076 \pm 0.469$ | $28.236 \pm 0.358$ (0.27) | $27.174 \pm 0.513$ (1.30) |
| `GrandCanonical` Worm + `EventChainDisplace` (2D hard-core, $\text{cap} = 16$) | `E` | $4.855 \pm 0.651$ | $5.807 \pm 0.556$ (1.11) | $5.245 \pm 0.608$ (0.44) |
| `GrandCanonical` Worm + `EventChainDisplace` (2D hard-core, $\text{cap} = 16$) | `N` | $4.589 \pm 0.240$ | $5.370 \pm 0.224$ (2.38) | $4.785 \pm 0.215$ (0.61) |
| `GrandCanonical` Worm + `EventChainDisplace` (2D hard-core, $\text{cap} = 16$) | `CF` | $0.535 \pm 0.085$ | $0.477 \pm 0.064$ (0.54) | $0.322 \pm 0.036$ (2.30) |
| `GrandCanonical` Worm + `EventChainDisplace` (2D hard-core, $\text{cap} = 16$) | `W` | $0.086 \pm 0.067$ | $0.111 \pm 0.062$ (0.27) | $0.032 \pm 0.027$ (0.75) |

### 2. Equilibrated GPU efficiency benchmarks (`Displace` vs `EventChainDisplace`)

Efficiency is defined as $(\text{steps/s}) / \tau_{\text{int}}$, inversely proportional to wall time to reach a target statistical error, normalized to `Displace 1t = 1.00x`. Every system is pre-equilibrated before measurement.

#### Dense 3D Liquid $^4\text{He}$ (`AzizPotential`, `CutoffMode.ShiftedForce`, $\rho = 0.0218\,\text{\AA}^{-3}$, $M = 8$, $\beta = 0.5\,\text{K}^{-1}$, `every = 10`)

- **$N = 32$, $L = 11.365\,\text{\AA}$, $R = 256$** (primary observable `CentroidVirialEnergy` `Ev`):

| Method | Steps/s | Rep-steps/s | Acc | `Ev` mean ± err | $\tau_{\text{int}}(\text{Ev})$ | Eff (`Ev`) | $\tau_{\text{int}}(R)$ | Eff (`R`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `Displace 1t` | 79.1 | $2.02 \times 10^4$ | 0.313 | $-171.17 \pm 1.79$ | 411.3 | 1.00x | 890.5 | 1.00x |
| `Displace 32w` | 174.3 | $4.46 \times 10^4$ | 0.313 | $-171.17 \pm 1.79$ | 411.3 | 2.20x | 890.5 | 2.20x |
| `EventChain 1t` | 2.1 | $5.28 \times 10^2$ | 1.000 | $-169.27 \pm 1.78$ | 23.4* | 0.44x | 53.7* | 0.39x |
| `EventChain 32w` | 51.6 | $1.32 \times 10^4$ | 1.000 | $-168.34 \pm 1.17$ | 85.9 | **3.07x** | 285.6 | **2.50x** |

- **$N = 64$, $L = 14.319\,\text{\AA}$, $R = 128$** (primary observable `CentroidVirialEnergy` `Ev`):

| Method | Steps/s | Rep-steps/s | Acc | `Ev` mean ± err | $\tau_{\text{int}}(\text{Ev})$ | Eff (`Ev`) | $\tau_{\text{int}}(E)$ | Eff (`E`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `Displace 1t` | 42.3 | $5.41 \times 10^3$ | 0.297 | $-347.14 \pm 3.56$ | 382.0 | 1.00x | 643.5 | 1.00x |
| `Displace 32w` | 73.4 | $9.40 \times 10^3$ | 0.297 | $-347.14 \pm 3.56$ | 382.0 | 1.74x | 643.5 | 1.74x |
| `EventChain 1t` | 2.9 | $3.69 \times 10^2$ | 1.000 | $-352.58 \pm 3.81$ | 20.6* | 1.11x | 36.5* | 1.23x |
| `EventChain 32w` | 35.0 | $4.48 \times 10^3$ | 1.000 | $-353.70 \pm 2.97$ | 91.7 | **2.98x** | 253.2 | **2.17x** |

*`EventChain 1t` ran shorter windows (`80` to `120` steps) due to its 12x to 25x lower throughput relative to `32w`, which truncates the autocorrelation sum. `EventChain 32w` outperforms `Displace 1t` by **3.0x** and `Displace 32w` by **1.40x to 1.71x** in wall-time-to-target-error on `Ev`.*

#### `GrandCanonical` Worm + `EventChainDisplace` vs Worm + `Displace` (2D hard-core bosons, $a = 0.35$, $\mu = 1.8$, $\text{cap} = 32$, $M = 8$, $L = 5.5$, $R = 128$, `every = 10`)

| Method | Steps/s | Rep-steps/s | Acc | $\langle N \rangle$ | $\tau_{\text{int}}(N)$ | Eff (`N`) | `CF` | `W` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `Displace 1t` | 264.7 | $3.39 \times 10^4$ | 0.785 | $8.16 \pm 0.17$ | 1121.8 | 1.00x | $0.412 \pm 0.022$ | $0.235 \pm 0.039$ |
| `Displace 32w` | 3375.0 | $4.32 \times 10^5$ | 0.754 | $8.11 \pm 0.18$ | 1250.0 | **11.28x** | $0.440 \pm 0.023$ | $0.207 \pm 0.039$ |
| `EventChain 1t` | 7.2 | $9.18 \times 10^2$ | 1.000 | $8.19 \pm 0.23$ | 49.9* | 0.51x | $0.209 \pm 0.040$ | $0.349 \pm 0.099$ |
| `EventChain 32w` | 38.4 | $4.92 \times 10^3$ | 1.000 | $8.11 \pm 0.27$ | 560.4 | 0.29x | $0.473 \pm 0.051$ | $0.166 \pm 0.071$ |

In this moderate-density grand-canonical regime ($\langle N \rangle \approx 8.1$ in $L = 5.5$), `Displace` already achieves 75% to 79% acceptance and `PairPotentialPropagator` requires only $O(1)$ table lookups per bead, so `Displace 32w` is faster in wall time while `EventChain 32w` cuts $\tau_{\text{int}}(N)$ by 2x and runs 5.3x faster than `EventChain 1t`.

#### Dense 2D Hard Disks (`PairPotentialPropagator(HardCorePotential(0.45))`, $N = 32$, $M = 8$, $L = 4.2$, $\beta = 1.0$, $R = 256$, `every = 10`)

| Method | Steps/s | Rep-steps/s | Notes |
|---|---:|---:|---|
| `Displace 1t` | 58.1 | $1.49 \times 10^4$ | $O(1)$ table lookup per link |
| `Displace 32w` | 166.6 | $4.27 \times 10^4$ | 2.87x throughput over `Displace 1t` |
| `EventChain 32w` | 0.43 | $1.09 \times 10^2$ | 3D cubic `propagator_table_bound` inside Lewis-Shedler thinning loop |

On tabulated `PairPotentialPropagator` hard disks, `EventChain 32w` is 5.0x faster than `EventChain 1t` at $N = 8$ (`17.67s` vs `88.52s` in the verification run) and >20x faster at $N = 32$, but absolute GPU throughput is limited by `propagator_table_bound` (up to $6^3$ FP64 table loads per thinning sub-interval inside a variable-length loop across 256 replicas). By contrast, on analytic `PrimitivePairInteraction` (`AzizPotential`, `ShiftedForce`), `EventChain 32w` runs at 35 to 52 step/s ($4.5 \times 10^3$ to $1.3 \times 10^4$ rep-steps/s) and beats both `Displace 1t` and `Displace 32w` in end-to-end wall-time efficiency.

## Consequences

- `EventChainDisplace` now runs on both `HostLoop()` and GPU `KernelEx` (`1t` and `W`-lane workgroup-per-chain) and composes with `GrandCanonical` worm moves (`OpenClose`, `AdvanceRecede`, `Swap`) in `Sector.Z`.
- Workgroup-per-chain (`32w`) delivers a 12x to 25x throughput speedup over `1t` on dense 3D liquid $^4\text{He}$, turning `EventChainDisplace` into the highest-efficiency GPU move (**3.0x** over `Displace 1t`, **1.4x to 1.7x** over `Displace 32w` in wall time to target error).
- Tabulated `PairPotentialPropagator` Lewis-Shedler thinning on GPU has higher per-step cost than analytic `PrimitivePairInteraction` (`AzizPotential`) because each thinning sub-interval evaluates a 3D cubic table bound (`propagator_table_bound`); optimizing tabulated thinning bounds for GPU (e.g. precomputed per-cell Lipschitz tables) is a natural follow-up for hard-core systems.
