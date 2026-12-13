# 0097. Worm moves, grand-canonical ensemble, and G-sector observables on `KernelEx`

## Context

`KernelEx` runs independent replicas of a `Replicas` setup side by side as a `Chains` batch across CPU threads (`HostLoop`) or any KernelAbstractions device backend (`KernelAbstractions.CPU()`, `CUDABackend()`, `ROCBackend()`, `oneAPIBackend()`). Previously, `Chains` supported only `Canonical` systems, the three canonical moves (`Displace`, `Reshape`, `Permute`), and Z-sector observables.

With ADR 0084 (`#241`), `OpenClose` replaced its 16 kB visit-histogram table with a compact `SectorLedger` of two `SectorTally` structs and scalar counters, making per-chain device storage of `OpenClose` small and uniform across chains.

## Decision

1. **Storage-generic worm moves.** `SectorLedger`, `OpenClose`, `AdvanceRecede`, and `Swap` are immutable structs parameterised on their array and cell storage types, matching `Displace`, `Reshape`, and `Permute`:
   - `SectorLedger` holds its `current` and `previous` `SectorTally` values in a 2-element array, its running cycle sums in a 2-element `Float64` array, and its integer/flag state (`windows`, `epoch_end`, `was_open`, `begun`) in a 4-element `Int` array.
   - `OpenClose` holds `sector_weight` and `estimate` in a 2-element `Float64` array, its `SectorLedger`, a `tuned` cell (`Ref{Bool}` on a standalone system, 0D view in a batch), and its `MoveStats`.
   - `AdvanceRecede` and `Swap` parameterise on `MoveStats`.
   - `run_batch!` calls `resume_all!` on the host before launching a tuning batch, `settle_all!` after copying back from a tuning batch, and `check_tuned_all` before launching a measurement batch, matching `thermalise!` and `measure!` on a standalone `System`.

2. **Random streams for grand-canonical and worm moves.** All worm moves (`OpenClose`, `AdvanceRecede`, `Swap`) depend on the sector and particle count `N` and already draw from `s.rng`, each chain's own `PhiloxStream`. Move-type selection in `sweep!` stays on `s.choices`. In `Displace` and `Reshape`, particle and window selection draw from `s.choices` in `Canonical` (where `N` is fixed and identical across chains) and from `s.rng` in `GrandCanonical` (where `N` varies by chain and may be zero), keeping `s.choices` synchronised across chains and leaving standalone `System` (where `s.rng === s.choices`) bit-identical.

3. **Storage-generic G-sector observables.** `EndCandidates`, `CondensateFraction`, `OneBodyDensityMatrix`, `GreensFunction`, `PreparedOscillator`, and `RegionDensityMatrix` are parameterised on their `OpenClose`, buffer, and accumulator storage types and support `batched`, `chain_observable`, and `Adapt.adapt_structure`.
   - When building a `Chains` batch, `batched(o, layout, R, batched_moves)` binds each G-sector observable's `worm` field to the batched `OpenClose` in `b.moves`. Each chain's `chain_observable` then views that chain's own `OpenClose`, reading its tuned `sector_weight` during `observe_kernel!` without changing the kernel signature.
   - `normalise_log_weights!` uses explicit scalar loops over `eachindex` rather than `maximum`/`sum` broadcasts to avoid recursive `mapreduce_impl` on SPIR-V / PoCL and GPU backends.

## Alternatives not adopted

- **Shared `sector_weight` across all chains.** Averaging or broadcasting one `sector_weight` across chains would require a cross-chain reduction during thermalisation and couple chains before measurement. Letting each chain tune and settle its own `OpenClose` weight keeps every chain independent and reuses the single-chain `tune!` and `settle!` implementation unchanged.
- **Passing `b.moves` into `observe_kernel!`.** Binding `o.worm` to the batched `OpenClose` at batch construction keeps `observe_kernel!(b, observable)` independent of the move tuple and avoids recompiling observe kernels when moves change.

## Consequences

- `KernelEx(HostLoop())` and `KernelEx(backend)` support `Canonical` and `GrandCanonical` ensembles, all six built-in moves, and all built-in Z-sector and G-sector observables (`RegionDensityMatrix` with `Cells` on device backends, and all region types on `HostLoop`).
- Standalone `System` runs remain bit-identical.
