# 0088: DistributedEx, replicas on worker processes, in an extension

Status: accepted

## Context

ADR 0086 gives `Replicas` and the executors `SerialEx` and `ThreadedEx`. The design of #144
(comment of 2026-12-12, "Processes and nodes") adds `DistributedEx` for replicas on more
cores than one process holds. Trimming is not a constraint for parallel code, so the
executor may use a package that does not trim; the serial path keeps trimming, so the
dependency must not be loaded with the core.

## Decision

**The name is in the core, the methods in an extension.** `struct DistributedEx <:
AbstractExecutor` with a docstring is defined and exported in `src/replicas.jl`, because a
user types it; the methods are in `ext/PIMCDistributedExt.jl`, loaded when `Distributed` is.
`Distributed` is a weak dependency with compat `1`. A call without it throws an
`ArgumentError` that says to run `using Distributed`, where the call enters.

**The core calls one function per call and executor.** `thermalise!` and `measure!` on
`Replicas` check their arguments, then call `run_thermalise!` and `run_measure!`. The methods
for `SerialEx` and `ThreadedEx` stay in the core and are the loops of ADR 0086; the extension
adds the methods for `DistributedEx`. The fallback for any other executor throws, so a
`DistributedEx` can never run silently on the caller. `Replicas(...; executor =
DistributedEx())` builds the replicas on the caller in sequence, since a closure over its
memory cannot be sent; they move to workers only when a call runs them.

**Workers list.** `DistributedEx(; workers = Int[])`. An empty list means every worker at the
time of the call, so `addprocs` before the call is enough and nothing is decided when the
package loads. An empty list as "all" is the one convention that keeps the field a concrete
`Vector{Int}` without `nothing`, `Union` or a second type. The call throws an `ArgumentError`
if there is no worker other than the caller, if an id is listed twice, is unknown or is the
caller, and if a worker has not loaded PIMC (checked with `Base.root_module_exists`, one
round trip per worker, with the message `@everywhere using PIMC`).

**Stateless workers.** A call sends `(system, moves)` for `thermalise!`, and `(system, moves,
observables)` for `measure!` with the observables from `fresh`, runs the same `thermalise!` or
`measure!` of a system there, and brings the tuple back; the caller stores it in the replica.
The function that runs on the worker is `PIMC.thermalised` or `PIMC.measured`, in the core, so
a worker needs only `using PIMC`, not the extension. The tuple goes as one message, so the
`OpenClose` of a G-sector estimator and the one among the moves are one object on the worker
as on the caller. The system carries its generator, so a replica continues its stream, and the
results are bit-identical to `SerialEx` and `ThreadedEx`: the pool is formed by the caller in
the order of the replicas, as in ADR 0086. Only observables and moves cross the network for
the result, and the pool is O(levels).

**Scheduling.** The caller starts one task per worker; each takes the next replica when its
worker is free, so cost differences balance as with `pmap`, and the replicas are taken in
order. `pmap` with a `WorkerPool` was not used because it does not hand a call lost with its
worker back to the queue, and the rule below needs that.

**A worker that exits.** The call is rerun on another worker, and the call fails clearly only
when no worker is left. The replica is sent in full for each call, so its state at the start
of the call is on the caller, and the call is deterministic given that state: the rerun gives
the result that the lost call would have given, to the bit, which the test shows by killing a
worker in the middle of a call. Failing would throw away the replicas that finished, for a
fault that the design already makes cheap to repair. A loss is a `ProcessExitedException`, or
an error after which the worker is no longer in `procs()`. An error of the replica itself
(`RemoteException`) is not retried, because it would repeat; it stops the other tasks after
their current replica and is rethrown on the caller. A replica that kills every worker it runs
on fails after at most one attempt per worker. A hung worker is not detected.

**Setup of workers is documented, not coded.** The docstring says `addprocs` and `@everywhere
using PIMC`, that types of the user are loaded the same way, and how the workers of an SGE
parallel environment come from `PE_HOSTFILE` with `addprocs` over SSH. No function reads the
file.

**Gates.** The test file `test/system/replicas_distributed.jl` is picked up by the runner like
the other files (every file of `test/` outside `helpers`, `quality` and `trim`); it starts two
workers of its own with `addprocs` and removes them. The trim gate does not cover the
extension. The inference and allocation gates do not call it: the calls to workers return
`Any` by construction, so `@test_opt` would report what the design accepts, and an allocation
count of a call that serialises its arguments measures the network layer. What the core does
for every executor is covered by the existing gates through `SerialEx` and `ThreadedEx`. No
benchmark is added: the executor adds no sampling code path, and the cost it adds is the
transfer measured below, which a benchmark with worker processes would measure with the noise
of the network.

## Measured

On a cascadelake node of scc, two workers on the same node (loopback, so the network is a
memory copy), 3D helium-like, N = 64, M = 50, β = 0.5 K⁻¹, density 0.02198 Å⁻³, thermalised;
the payload is the serialised `(system, moves)`, the round trip the call of `thermalised` with
zero steps, and the call the same with steps. The payload is larger than the 2 MB of the
estimate in #144 because of the pair table of the interaction (8.65 MB with the table, 3.53 MB
with the primitive Aziz action, whose table is not in the system) and the capacity of the
grand-canonical system (13.7 MB at capacity 128).

| system | payload | round trip | steps per second | share at 10⁴ steps | at 10⁵ | at 10⁶ |
|---|---|---|---|---|---|---|
| canonical, table | 8.65 MB | 4.7 ms | 37 k | 2.4 % | 0.2 % | 0.0 % |
| canonical, primitive | 3.53 MB | 2.1 ms | 53 k | 1.0 % | 0.1 % | 0.0 % |
| grand canonical, primitive | 13.7 MB | 11.4 ms | 47 k | 2.6 % | 0.3 % | 0.0 % |

The transfer is below 3 % of a call of 10⁴ steps and negligible beyond. Between nodes the
payload goes through a link: at 10 Gb/s both directions take 14 to 22 ms (8.65 to 13.7 MB),
below 10 % of a call of 10⁴ steps at these rates and 1 % at 10⁵; at 1 Gb/s 140 to 220 ms,
which asks for 10⁵ steps or more. Calls of seconds or longer are the regime of the executor.

## Not adopted

- **Malt.jl.** A sandbox for Pluto: no `@everywhere`, no shared function definitions, and
  exceptions come back as text. ParallelTestRunner uses it for the test processes, which is
  what it is for.
- **DistributedNext.jl.** A fork of the standard library; nothing we use differs, and a second Distributed would split the packages of a user's session.
- **The SGE manager of ClusterManagers.jl.** Unmaintained; `addprocs` over SSH with the
  hosts of `PE_HOSTFILE` does the same without a dependency.
- **Dagger.jl.** Heavy, and it solves the scheduling of a graph of tasks; replicas are
  independent calls of one kind.
- **MPI.jl.** Reserved for coupled replicas (tempering), through the extension of #144 item 6.
- **Array jobs with an offline merge** remain the route for large SGE runs: no network
  between nodes, and a killed task resumes alone. `DistributedEx` serves what fits in one
  job or one session.
- **Workers that keep the replicas between calls.** It saves the transfer, which is small
  where the executor is useful, and costs a lost replica when a worker dies, a second place
  for the state of a replica, and a call for the observables. Not adopted until a measurement
  of the transfer asks for it.
- **A cache of the immutable setup on the workers.** The potential, interaction and
  action are sent with every call, up to 8.65 MB of a table. The saving is below the share in
  the table at 10⁵ steps, and a cache needs a key and an invalidation.
- **`pmap` with a `WorkerPool`.** See Scheduling.
- **A function that reads `PE_HOSTFILE`.** A second way to start workers, with the shell and
  the scheduler outside the package.
- **`nothing` as the default of `workers`.** A Union field.

## Consequences

- `DistributedEx` is exported; `run_thermalise!`, `run_measure!`, `thermalised` and
  `measured` are internal.
- Parallel code is not trimmed; the serial path is unchanged.
- A new executor is a type and two methods, in the core or in an extension.
- Types of the user must be loaded on the workers; an unloaded one fails on the worker with a
  `RemoteException`.
