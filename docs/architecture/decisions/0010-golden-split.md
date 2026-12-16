# 0010: Golden records: exact chain, tolerant energy, and cross-target reproducibility

Status: accepted (amended for cross-target, multi-thread, and backend reproducibility, #144)

## Context

Re-associating a floating-point sum changes the energy estimate by tens of ULP without changing a single random draw or position. Parallel execution (replicas on threads, MPI/Distributed executors, and GPU kernels in `KernelEx`/`CheckerboardEx`) and heterogeneous CPU architectures (`x86_64` vs `arm64`, differing FMA contraction and SIMD instruction sets) further distinguish bit-identical single-target replay from cross-target equivalence.

## Decision

1. **Same machine, Julia version, and CPU target:** each workload records its chain (positions and attempt counts) bit-identically and its energy to 1000 ULP (`make quality/golden`).
2. **Across thread counts and CPU process executors (`SerialEx`, `ThreadedEx`, `DistributedEx`, `MPIEx`):** replica streams derive from `(seed, replica)` via `replica_seed` (ADR 0086) and observables pool in deterministic replica order, so results are bit-identical across thread counts and process layouts on the same target.
3. **Across CPU architectures (`x86_64`, `arm64`) and GPU backends (`KernelEx`, `CheckerboardEx`):** chains take the same accept/reject decisions and positions modulo `L` agree within a few ULP (FMA fusion on device or another ISA can shift coordinates by a few `eps(L/2)`). CI runs `golden-arm64` on `ubuntu-24.04-arm` alongside the `x86_64` golden gate, and GPU tests verify decision and observable agreement against `HostLoop` / `KernelAbstractions.CPU()`.

## Consequences

Pure refactors must keep chains bit-identical on the same target and across thread counts. Changes that reorder random draws re-record both chain and energy and say so in the commit. Cross-target and GPU changes are checked against decision equivalence and ULP bounds rather than requiring bit-identical FMA rounding across ISAs.
