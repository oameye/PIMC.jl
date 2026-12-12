# 0094: MPIEx in weak-dependency extension PIMCMPIExt

Status: accepted

## Context

`ThreadedEx` scales independent [`Replicas`](@ref) and [`Tempering`](@ref) across the cores of
one shared-memory node, and `DistributedEx` (ADR 0088) distributes independent replicas across
Julia worker processes over TCP/SSH without requiring MPI. On HPC clusters, however, multi-node
jobs launch under `mpiexec` or `srun` over low-latency RDMA interconnects, and coupled
non-reversible parallel tempering (ADR 0089) across nodes needs direct point-to-point neighbor
exchanges rather than routing every configuration through a single coordinator process (#144
item 5).

At the same time, core `PIMC` must stay free of `MPI`, `MPIPreferences`, and JLL binaries so
that single-node installs remain lightweight and `juliac --trim=safe` stays green.

## Decision

**`MPI` is a weak dependency with package extension `PIMCMPIExt`.** `Project.toml` declares
`MPI` under `[weakdeps]` with `[extensions] PIMCMPIExt = "MPI"` and `[compat] MPI = "0.20"`.
Core `[deps]` is unchanged and `src/` never imports `MPI`. Core `src/replicas.jl` exports a
lightweight concrete executor struct `MPIEx{C, E <: AbstractExecutor}` holding the communicator
`comm::C` and a `local_executor::E` (defaulting to `SerialEx()`, optionally `ThreadedEx()` for
hybrid MPI + threads per rank). Calling `thermalise!` or `measure!` with `MPIEx` before
loading `MPI` throws `ArgumentError("load MPI (`using MPI`) to use MPIEx")`.

**Independent `Replicas` on `MPIEx` are bit-identical to `SerialEx` and `ThreadedEx`.**
`rank_replicas(count, nprocs, rank)` partitions `1:count` into contiguous ascending blocks
across ranks `0:(nprocs - 1)`. During `thermalise!`, each rank runs only its assigned block
using `executor.local_executor` with zero communication. During `measure!`, each rank measures
its assigned block into `parts[local_range]`, packs the accumulator fields
(`BinningAccumulator`, `RatioAccumulator`, `HistogramAccumulator`) of its local parts into a
binary byte buffer via the same `@generated` fieldwise walk as `pool!`, gathers all parts onto
every rank with `MPI.Allgatherv!`, and unpacks them into `parts[1:count]` before `measure!`
pools them in strict replica order `1:count`. Because the binary representation is exact and
pooling order is identical, `estimate`, `distribution`, `replica_error`, and `sample_count`
match `SerialEx()` and `ThreadedEx()` to the bit on every rank, for any rank count (including
`nprocs > count` and `nprocs < count`).

**Coupled multi-node NRPT (`Tempering` on `MPIEx`) uses pairwise `MPI.Sendrecv!`.** With
`MPI.Comm_size(comm) == length(t)`, rank `r` owns replica `idx = r + 1` and runs `swap_every`
local Monte Carlo steps on `t.systems[idx]`. On each DEO swap round (parity alternating
odd/even), each active pair `(a, a + 1)` communicates directly between ranks `a - 1` and `a`
with zero central coordinator:

1. The two ranks exchange coordinate arrays `s.r` and metadata `(next, count, worm, direction)`
   into their local scratch `t.systems[partner]` via `MPI.Sendrecv!`.
2. Each rank evaluates its own half `half_log_weight_difference(s_self, m_self, s_partner, m_partner)`,
   which reads only its own caches and the partner's raw configuration.
3. The two ranks exchange the single `Float64` half-weight via `MPI.Sendrecv!` and compute
   `Δ = half_a + half_b` in the same operand order on both ranks.
4. Both ranks seed a `Xoshiro` generator from `pair_swap_seed(t.seed, round, pair_idx)` and
   evaluate `metropolis(pair_rng, Δ)`, reaching the exact same accept/reject decision.
5. On acceptance, each rank copies the partner configuration into `t.systems[idx]`, updates
   `worm.limit`, calls `refresh_caches!`, and adopts the partner's walker direction label.

At the end of `thermalise!` and `measure!`, a single lightweight collective synchronizes
`swap_attempts`, `swap_accepts`, `trips`, `direction`, and (in `measure!`) the per-replica
observable accumulators across all ranks so `swap_rates(t)`, `round_trips(t)`, and
`estimate(obs[i])` are consistent on every rank.

### Choosing an executor

| Executor | Scope | Best for | Communication | Core dependency |
| --- | --- | --- | --- | --- |
| `SerialEx` | 1 thread, 1 process | Debugging, tiny runs, reference baseline | None | Base |
| `ThreadedEx` | 1 node, shared memory | Multi-core `Replicas` and `Tempering` on one machine | Shared memory | Base (`Threads`) |
| `DistributedEx` | Multi-process / ad-hoc nodes | Embarrassingly parallel `Replicas` without MPI, fault-tolerant workers | Julia `Distributed` RPC | Weakdep (`Distributed`) |
| `MPIEx` | Multi-node HPC (`mpiexec`/`srun`) | Large-scale `Replicas` (hybrid MPI + threads) and multi-node coupled `Tempering` | `MPI.Allgatherv!` / pairwise `MPI.Sendrecv!` | Weakdep (`MPI`) |
| `KernelEx` | GPU device | Massively parallel batched chains on accelerators | Device-local | GPU extension |

### Measured communication cost

Measured on 4 local ranks (`MPICH_jll` v5.0.3 via `MPI.mpiexec() -n 4`, Julia 1.13):

- **`Replicas` (`pair_N2_M10`, 4 replicas, 100,000 steps):** total `measure!` wall time
  `70.6 ms`; zero-step `measure!` overhead (allocation of fresh parts + `MPI.Allgatherv!` +
  `pool!`) `1.62 ms` per call (`< 0.02 %` of a 10 s production run).
- **`Tempering` (4-temperature harmonic-trap ladder, `N = 2, M = 8, dim = 2`, 20,000 steps):**
  `5.90 ms` with 1 swap round vs `8.72 ms` with `swap_every = 50` (400 DEO rounds), giving an
  amortized DEO swap-round overhead of **`7.1 us/round`** (including `MPI.Sendrecv!` of
  coordinates, metadata, and half log-weight, exact cross-action evaluation, and
  `refresh_caches!` on accepted swaps).

## Not adopted

- **Making `MPI` a hard dependency of core `PIMC`.** Pulling `MPI` and its JLL artifacts into
  `[deps]` increases install weight and breaks `juliac --trim=safe`.
- **Central coordinator rank for MPI DEO swaps.** Gathering all `K` configurations to rank 0
  every `swap_every` steps serializes communication in `O(K)` time and memory; pairwise
  `MPI.Sendrecv!` runs all `K/2` disjoint pairs in parallel in `O(1)` communication rounds.
- **Using `Serialization.serialize` for MPI transfers.** Serializing full `System` or
  observable structs would transmit immutable setup products and scratch buffers; packing only
  accumulator fields and raw configuration arrays keeps messages minimal and fixed-format.
- **Forcing single-threaded ranks inside `MPIEx`.** Accepting `local_executor = ThreadedEx()`
  supports hybrid MPI + threads on multi-core nodes without a separate executor type.

## Consequences

- `MPIEx` is exported from `PIMC`; `PIMCMPIExt` loads automatically when the user runs
  `using MPI`.
- Core `[deps]` is unchanged and core `PIMC` remains trimmable.
- `test/system/mpi_ext.jl` verifies missing-extension errors, uninitialized-MPI checks,
  4-rank bit-identical `Replicas`, and 4-rank exact finite-M `Tempering` on both canonical
  `β` and grand-canonical `μ` ladders.
