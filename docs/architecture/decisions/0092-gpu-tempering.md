# 0092: GPU-resident batched non-reversible parallel tempering (DEO)

Status: proposed

## Context

Parallel tempering exchanges configurations between adjacent inverse temperatures `β_1, ..., β_K` to accelerate mixing across energy barriers and permutation sectors. A single tempering ladder typically has only `K = 8` to `32` temperatures, which is far too small to saturate a GPU (ADR 0087 shows that a GPU needs `10^3` to `10^5` chains to reach peak throughput). Running swaps on the host would also force a full device-to-host and host-to-device transfer on every swap round, destroying device occupancy.

Non-reversible parallel tempering (NRPT, Syed et al., JRSS-B 2022) replaces random adjacent-pair selection with deterministic even-odd (DEO) sweeps: odd pairs `(1, 2), (3, 4), ...` on even rounds and even pairs `(2, 3), (4, 5), ...` on odd rounds. Within each round, all active pairs are disjoint, making them naturally parallel on a GPU without locks or atomic operations, while achieving ballistic rather than diffusive replica transport across the temperature ladder.

## Decision

**Batch `L` independent ladders of `K` temperatures side by side.** `TemperingBatch(s, moves, betas; ladders = L, executor = KernelEx(...))` creates `R = L * K` canonical chains in one `Chains` batch, where chain `c = (l - 1) * K + k` belongs to ladder `l` at inverse temperature `betas[k]` and imaginary time step `τ = betas[k] / M`. Each chain keeps its own tuned move sizes (`Displace`, `Reshape`) and Philox stream so hotter and colder slots tune independently.

**Per-chain `β` and `τ` in `Chains`.** `Chains.setup` holds `β` and `τ` either as scalars (`Float64`, for `Replicas`) or as device-adapted vectors (`AbstractVector{Float64}` of length `R`, for `TemperingBatch`), read in `chain(b, c)` via `chain_scalar`. This adds zero runtime overhead or `Union` types to `Replicas`, and reuses `move_kernel!`, `observe_kernel!`, and `sweep!` with no duplicate physics code.

**Device-side DEO swap kernel with zero mid-run host transfers.** `TemperingState` holds per-pair Philox counters (`swap_counters`), swap acceptance and attempt counts (`swap_accepted`, `swap_attempts`), replica direction labels (`direction`), and per-ladder round-trip counts (`trips`), and is adapted to the device alongside `Chains` via `Adapt.@adapt_structure`. During `thermalise!` and `measure!`, `tempering_loop!` alternates `move_kernel!`, `observe_kernel!` (during measurement), and `deo_swap_kernel!` on the device with a single `synchronize` at the end of the run and zero host-device transfers during the loop.

**Exact canonical swap log-ratio in `Float64`.** For each active pair `(l, k) <-> (l, k + 1)`, `deo_swap_pair!` computes

`Δ = ln W(X_{k+1}; β_k) + ln W(X_k; β_{k+1}) - ln W(X_k; β_k) - ln W(X_{k+1}; β_{k+1})`

in double precision without `@fastmath`, including the periodic-image kinetic action (`torus_log_propagator`), external potential, pair action, and both uncoupled and coupled `TakahashiImada` force terms. The kinetic normalisation `(4πλτ)^(-dNM/2)` cancels identically at fixed `N` and `M`. Swap uniforms come from a per-pair `PhiloxStream` keyed by `(swap_key, (l - 1) * (K - 1) + k)`, making decisions deterministic across CPU and GPU backends. On acceptance, configurations (`r`, `next`, `state`) are swapped in place and all caches (`pot`, `radius`, `pairs`, `force_cache`) are refreshed so `check_invariants` holds on every chain.

**Lock-free round-trip tracking.** Each slot `(k, l)` carries a direction label (`+1` heading up from slot `1`, `-1` heading down from slot `K`, `0` unmarked). Only an accepted swap at `k == 1` with incoming direction `-1` increments `trips[l]`, so at most one work-item per ladder writes `trips[l]` in any DEO round, requiring no atomic operations on any backend.

**Pooled per-temperature observables.** `measure!(tb, observables_per_temp; steps, every, swap_every, executor)` takes a vector of `K` observable tuples (or named tuples), one per temperature level, and pools samples from all `L` ladders at temperature `k` into `observables_per_temp[k]` after the device run completes.

**Boundary restrictions.** `TemperingBatch` requires a canonical system in `Sector.Z`, canonical moves (`Displace`, `Reshape`, `Permute`), Z-sector observables, at least two positive finite inverse temperatures, `ladders >= 1`, and an interaction valid at every time step `betas[k] / M` (validated via `prepare_interaction` and `check_pair_box` at construction; tabulated propagators tied to a single `τ` are rejected with an `ArgumentError`).

## Considered and not adopted

- **Swapping temperature indices instead of configurations.** Leaving configurations in place and swapping `β[c], τ[c]` avoids copying `r`, but couples every chain's tuned move sizes (`Displace.step`, `Reshape.slices`) and observable accumulators to a moving temperature, requiring indirection in `observe_kernel!` and per-temperature move-size lookup. Swapping configurations in place runs only once every `swap_every` steps, keeps every temperature slot's move tuning and observable accumulator fixed, and keeps `move_kernel!` and `observe_kernel!` unchanged.
- **Host-side swaps between device launches.** Transferring configurations to the host every `swap_every` steps would serialize the pipeline over PCIe and prevent asynchronous kernel queuing.
- **Separate `TemperingChains` struct duplicating `Chains`.** Adding `chain_scalar` to `Chains` avoids duplicating all array batching, view construction, and Adapt wiring.

## Consequences

- `TemperingBatch`, `swap_rates`, and `round_trips` are exported from `PIMC`; `chain(tb, c)` and `nchains(tb)` extend the existing `public` batch interface.
- Works identically on `KernelEx(HostLoop())` and any `KernelAbstractions` backend (`KernelAbstractions.CPU()`, `CUDABackend()`, `ROCBackend()`, `oneAPIBackend()`) with zero vendor-specific code.
- Covered by `test/moves/gpu_tempering.jl`, `test/quality/concrete_types.jl`, `test/quality/inference.jl`, and `test/trim/public_calls.jl`.
