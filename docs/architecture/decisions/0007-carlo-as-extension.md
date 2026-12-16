# 0007: Weak-dependency extensions for Carlo.jl, MPI, Distributed, and GPU backends

Status: accepted (implemented in `PIMCCarloExt` alongside `PIMCDistributedExt`, `PIMCMPIExt`, and `PIMCKernelAbstractionsExt`, #144)

## Context

Core `PIMC` maintains a minimal dependency footprint, fast load time (0.06 s), an allocation-free hot loop, and full trimmability under `juliac --trim=safe`. External parallel and job-management ecosystems break one or more of those constraints:

- **Carlo.jl** offers MPI job scheduling, HDF5 checkpoints, rebinning, and jackknife evaluables, but brings ~80 dependencies (including `MPI`, `MPIPreferences`, and `HDF5`), 0.47 s load time, a dynamic scheduler, and `AbstractDict`/`Symbol` interfaces that do not trim.
- **GPU backends** (`KernelAbstractions.jl`, `CUDA.jl`, `AMDGPU.jl`, `oneAPI.jl`) and **MPI.jl** / **Distributed** do not trim, and `KernelAbstractions.CPU()` routes through PoCL/SPIR-V rather than native CPU code.

## Decision

1. **Core `PIMC` stays pure, allocation-free, and trimmable.** Core `[deps]` never includes `Carlo`, `MPI`, `Distributed`, `Adapt`, or `KernelAbstractions`, and the CPU hot path never runs through `KernelAbstractions`.
2. **All non-trimmable parallel and job-runner integrations live in weak-dependency package extensions** (exempt from the trim gate): `PIMCDistributedExt` (ADR 0088), `PIMCKernelAbstractionsExt` (ADR 0087), `PIMCMPIExt` (ADR 0094), and `PIMCCarloExt` (loaded with `using Carlo`, exposed via `PIMC.carlo_mc()`).
3. **`PIMCCarloExt` isolates Carlo's untyped parameter dictionary at initialisation.** `Carlo.init!` builds a concretely typed `CarloRunner` once; `Carlo.sweep!` crosses one function barrier into PIMC's allocation-free `sweep!` while keeping `System.rng` in lockstep with `MCContext.rng`; `Carlo.measure!` forwards estimator samples; `Carlo.write_checkpoint` and `Carlo.read_checkpoint!` wrap PIMC's versioned binary state format (ADR 0091) inside Carlo's HDF5 checkpoint group for bit-identical restarts; and `Carlo.register_evaluables` registers derived ratios (`:superfluid_fraction`, `:exchange_fraction`, `:energy_per_particle`, `:compressibility`) for Carlo's jackknife.

## Consequences

- The core allocation, inference, and `juliac --trim=safe` gates remain unchanged and apply solely to core `PIMC`.
- Users who do not load `Carlo`, `MPI`, `Distributed`, or `KernelAbstractions` pay zero dependency or load-time cost.
- Users who run Carlo jobs load `using PIMC, Carlo` and pass `carlo_mc()` to `Carlo.JobInfo`.
