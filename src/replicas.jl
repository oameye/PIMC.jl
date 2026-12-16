# Independent replicas of one setup, run by an executor. It depends on run.jl and nothing
# depends on it. Every replica owns its system, its moves and its generator, so the executors
# share nothing but the immutable setup products, and a result does not depend on where a
# replica ran (docs/architecture/decisions/0086-replicas-and-executors.md).

# ---------------------------------------------------------------------------------------------
# Streams

# One step of SplitMix64 (Steele, Lea and Flood, OOPSLA 2014) from the state `x`: a bijection
# of UInt64 with full avalanche, fixed by its constants and so stable across Julia versions.
function splitmix64(x::UInt64)
    z = x + 0x9e3779b97f4a7c15
    z = (z ⊻ (z >> 30)) * 0xbf58476d1ce4e5b9
    z = (z ⊻ (z >> 27)) * 0x94d049bb133111eb
    return z ⊻ (z >> 31)
end

"""
    replica_seed(seed::Integer, r::Integer) -> Int128

The seed of replica `r` of a setup seeded with `seed`: the one derivation of every replica
stream, so that a result depends on `(seed, r)` alone, not on the executor or the thread
count. Write the 128 bits of `seed` as the words `lo` and `hi`; then with SplitMix64 `m`,
`h = m(m(m(lo) ⊻ hi) ⊻ r)`, `a = m(h)`, `b = m(a)`, and the seed is the 126-bit number
`2¹²⁶ + (a >> 2)·2⁶⁴ + b`. Different pairs give different seeds up to the collisions of a
64-bit hash. Every replica seed is at least `2¹²⁶`, whereas the seed of a [`System`](@ref)
is a random 64-bit number by default and a small number by habit, so no replica stream
coincides with the stream of a `System` unless its seed is given at that magnitude.
A replica of `s` is seeded with `replica_seed(rng_seed(s), r)`, and
`System(...; seed = replica_seed(seed, r))` repeats the replica's stream.
"""
function replica_seed(seed::Integer, r::Integer)
    typemin(Int128) <= seed <= typemax(Int128) || throw(ArgumentError("seed must fit in an Int128"))
    r >= 1 || throw(ArgumentError("the replica index must be positive, got $r"))
    bits = reinterpret(UInt128, Int128(seed))
    lo, hi = UInt64(bits & typemax(UInt64)), UInt64(bits >> 64)
    h = splitmix64(splitmix64(splitmix64(lo) ⊻ hi) ⊻ UInt64(r))
    a = splitmix64(h)
    b = splitmix64(a)
    return Int128((UInt128(1) << 126) | (UInt128(a >> 2) << 64) | UInt128(b))
end

# ---------------------------------------------------------------------------------------------
# Copies

# A copy of `x` that shares no mutable state with it. The immutable setup products, the
# potential, the interaction and the action, are shared; ensembles copy any mutable state
# through `own`; arrays, cells and mutable structs are copied field by field through their
# default constructors.
duplicate(x::AbstractPotential) = x
duplicate(x::AbstractInteraction) = x
duplicate(x::AbstractAction) = x
duplicate(x::AbstractEnsemble) = own(x)
duplicate(x::Xoshiro) = copy(x)
duplicate(x::AbstractArray) = isbitstype(eltype(x)) ? copy(x) : map(duplicate, x)
duplicate(x::Tuple) = map(duplicate, x)
@generated function duplicate(x::T) where {T}
    isbitstype(T) && return :x
    return :($T($((:(duplicate(getfield(x, $i))) for i in 1:fieldcount(T))...)))
end

# The system `s` with the generator of `seed`, sharing nothing mutable with it.
function reseeded(s::System, seed::Int128)
    rng = Xoshiro(seed)
    return System(
        s.dim, s.M, s.β, s.τ, s.L, s.λ, s.potential, s.interaction, s.action, own(s.ensemble),
        duplicate(s.r), duplicate(s.pot), duplicate(s.radius), duplicate(s.pairs), duplicate(s.next), duplicate(s.prev), duplicate(s.state),
        seed_words(seed), rng, rng, BinningAccumulator(), duplicate(s.work), duplicate(s.force_cache), duplicate(s.cells),
    )
end

# A copy of the observable `o` without samples, to be measured with `moves`: the accumulators
# are empty, the buffers are copies, the `OpenClose` of a G-sector estimator is the one among
# `moves`, and immutable setup data is shared.
fresh(::BinningAccumulator, ::Tuple) = BinningAccumulator()
fresh(::RatioAccumulator, ::Tuple) = RatioAccumulator()
fresh(h::HistogramAccumulator, ::Tuple) = HistogramAccumulator(npoints(h); denominators = size(h.denominators, 1))
fresh(::OpenClose, moves::Tuple) = worm_move(moves)
fresh(x::OscillatorBasis, ::Tuple) = x
fresh(x::Shell, ::Tuple) = x
fresh(x::AbstractArray, moves::Tuple) = isbitstype(eltype(x)) ? copy(x) : map(e -> fresh(e, moves), x)
fresh(x::Tuple, moves::Tuple) = map(e -> fresh(e, moves), x)
fresh(x::NamedTuple, moves::Tuple) = map(e -> fresh(e, moves), x)
@generated function fresh(x::T, moves::Tuple) where {T}
    isbitstype(T) && return :x
    return :($T($((:(fresh(getfield(x, $i), moves)) for i in 1:fieldcount(T))...)))
end

# ---------------------------------------------------------------------------------------------
# Pooling observables

pool!(::AbstractArray, ::AbstractArray) = nothing
pool!(::OpenClose, ::OpenClose) = nothing
@generated function pool!(dest::T1, src::T2) where {T1, T2}
    T1.name === T2.name && fieldcount(T1) == fieldcount(T2) ||
        return :(throw(ArgumentError("cannot pool $(typeof(dest)) with $(typeof(src))")))
    isbitstype(T1) && return :dest
    return quote
        $((:(pool!(getfield(dest, $i), getfield(src, $i))) for i in 1:fieldcount(T1))...)
        return dest
    end
end

# ---------------------------------------------------------------------------------------------
# Executors

"""
Where the replicas of a [`Replicas`](@ref) or [`Tempering`](@ref) run: [`SerialEx`](@ref),
[`ThreadedEx`](@ref), [`DistributedEx`](@ref), or [`MPIEx`](@ref). Each replica owns its
system, its moves and its generator, and the results of [`Replicas`](@ref) are merged in the
order of the replicas, so every executor gives bit-identical results at any thread, worker
or rank count.
"""
abstract type AbstractExecutor end

"""
    SerialEx()

The executor that runs the replicas one after the other on the calling task.
"""
struct SerialEx <: AbstractExecutor end

"""
    ThreadedEx()

The executor that starts one `Threads.@spawn` task per replica and waits for all of them, so
with `julia -t T` up to `T` replicas run at once. It gives the same results as
[`SerialEx`](@ref), to the bit, whatever `T`.
"""
struct ThreadedEx <: AbstractExecutor end

"""
    DistributedEx(; workers = Int[])

The executor that runs each replica on a worker process of the standard library `Distributed`,
which must be loaded (`using Distributed`) for a call to work; the methods are in the
extension `PIMCDistributedExt`. Without it, a call throws an `ArgumentError`. `workers` lists
the worker ids to use; the default, an empty list, means every worker at the time of the
call, so `addprocs` before the call is enough. At least one worker other than the process
itself is needed.

A call sends each replica, its system and its moves, to a worker, runs it there and brings it
back, so a worker keeps nothing between calls. A free worker takes the next replica, as in
`pmap`, so replicas of unequal cost balance. The results are those of [`SerialEx`](@ref), to
the bit, because the system carries its generator. A worker that exits during a call leaves
its replica to another worker, which reruns that call from the state the replica was sent in;
the call throws only when no worker is left. An error in a replica rethrows on the caller as
a `Distributed.RemoteException`.

Every worker needs PathIntegralMonteCarlo and the types of your own potentials, interactions and observables
loaded before the call, which `@everywhere` does:

```julia
using Distributed
addprocs(4; exeflags = "--project")
@everywhere using PathIntegralMonteCarlo
measure!(r, observables; steps = 10^6, executor = DistributedEx())
```

In a job of an SGE parallel environment, the workers come from the hosts of the job, which
`PE_HOSTFILE` lists with their slots (host, slots, queue, processors):

```julia
hosts = [(h, parse(Int, n)) for (h, n) in (split(l)[1:2] for l in eachline(ENV["PE_HOSTFILE"]))]
addprocs(hosts; exeflags = "--project", dir = pwd())
```

Every call moves the replica over the network twice, so the call should compute for much
longer than that takes; for larger runs than one job holds, run independent processes and
merge their results afterwards.
"""
struct DistributedEx <: AbstractExecutor
    workers::Vector{Int}
end
DistributedEx(; workers::AbstractVector{<:Integer} = Int[]) = DistributedEx(Vector{Int}(workers))

"""
    MPIEx(comm; local_executor = SerialEx())

The executor that distributes replicas or a [`Tempering`](@ref) ladder across the ranks of
the MPI communicator `comm`. It is implemented by the weak-dependency extension
`PIMCMPIExt` and requires `using MPI` and `MPI.Init()` before the call.

For [`Replicas`](@ref), the replicas are partitioned into contiguous blocks across the ranks;
each rank runs its assigned replicas with `local_executor` ([`SerialEx`](@ref) or
[`ThreadedEx`](@ref)), and [`measure!`](@ref) gathers the observable accumulators onto every
rank in strict replica order `1:length(r)` before pooling, so [`estimate`](@ref),
[`distribution`](@ref), and [`replica_error`](@ref) are bit-identical to [`SerialEx`](@ref)
and [`ThreadedEx`](@ref).

For [`Tempering`](@ref), `MPI.Comm_size(comm)` must equal `length(t)`: rank `r` owns replica
`r + 1`, paired neighbor ranks exchange configurations directly via `MPI.Sendrecv!` on each
DEO swap round, and `measure!` gathers the per-replica observables and swap statistics onto
every rank.
"""
struct MPIEx{C, E <: AbstractExecutor} <: AbstractExecutor
    comm::C
    local_executor::E
end
MPIEx(comm; local_executor::AbstractExecutor = SerialEx()) = MPIEx(comm, local_executor)

function foreach_replica(f::F, ::SerialEx, count::Int) where {F}
    for r in 1:count
        f(r)
    end
    return nothing
end

function foreach_replica(f::F, ::ThreadedEx, count::Int) where {F}
    # Tasks migrate between threads, so nothing here is indexed by the thread. All tasks are
    # waited for before a failure is rethrown, so none outlives the call.
    tasks = Task[Threads.@spawn(f(r)) for r in 1:count]
    for task in tasks
        wait(task; throw = false)
    end
    foreach(fetch, tasks)
    return nothing
end

foreach_replica(f::F, executor::MPIEx, count::Int) where {F} =
    foreach_replica(f, executor.local_executor, count)

# A closure over the memory of the caller cannot be sent to a process, so the replicas of a
# `DistributedEx` are built in sequence on the caller and move to their workers when they run.
foreach_replica(f::F, ::DistributedEx, count::Int) where {F} = foreach_replica(f, SerialEx(), count)

# ---------------------------------------------------------------------------------------------
# Executor dispatch for Replicas. Local executors run in place; `MPIEx` is implemented by
# `ext/PIMCMPIExt.jl` and `DistributedEx` by `ext/PIMCDistributedExt.jl` (which runs
# `thermalised` and `measured` on the workers).

function run_thermalise!(r, steps::Int, executor::SerialEx)
    foreach_replica(i -> thermalise!(r.systems[i], r.moves[i]; steps), executor, length(r))
    return nothing
end

function run_thermalise!(r, steps::Int, executor::ThreadedEx)
    foreach_replica(i -> thermalise!(r.systems[i], r.moves[i]; steps), executor, length(r))
    return nothing
end

function run_measure!(r, parts, steps::Int, every::Int, executor::SerialEx)
    foreach_replica(i -> measure!(r.systems[i], r.moves[i], parts[i]; steps, every), executor, length(r))
    return nothing
end

function run_measure!(r, parts, steps::Int, every::Int, executor::ThreadedEx)
    foreach_replica(i -> measure!(r.systems[i], r.moves[i], parts[i]; steps, every), executor, length(r))
    return nothing
end

run_thermalise!(r, steps::Int, executor::AbstractExecutor) = throw(missing_extension(executor))
run_measure!(r, parts, steps::Int, every::Int, executor::AbstractExecutor) = throw(missing_extension(executor))

missing_extension(::MPIEx) = ArgumentError("load MPI (`using MPI`) to use MPIEx")
missing_extension(::DistributedEx) = ArgumentError("DistributedEx needs the standard library Distributed: run `using Distributed` before the call")
missing_extension(executor::AbstractExecutor) = MethodError(run_thermalise!, (executor,))

# The calls of one replica on a worker: the replica comes back with what the call did to it.
# Sent as one tuple, so that the `OpenClose` of a G-sector estimator and the one among the
# moves stay the same object on the worker.
function thermalised((s, moves), steps::Int)
    thermalise!(s, moves; steps)
    return (s, moves)
end

function measured((s, moves, part), steps::Int, every::Int)
    measure!(s, moves, part; steps, every)
    return (s, moves, part)
end
# ---------------------------------------------------------------------------------------------
# Replicas

"""
    Replicas(s::System, moves::Tuple; count, offset = 0, executor = ThreadedEx())

`count` independent copies of the system `s` and of its `moves`, the moves with their tuned
sizes and statistics, each with a generator seeded by [`replica_seed`](@ref)`(rng_seed(s),
offset + r)` for `r = 1, ..., count`. Setting `offset` to the number of replicas already run
launches a fresh independent batch whose streams do not overlap earlier batches. Every copy
starts from the configuration of `s`; `s` and `moves` are not changed and share nothing
mutable with the replicas. The potential, the interaction, the action and the ensemble are
immutable and shared. A move or an observable of a type of your own is copied through the
default constructor of its type, and must give its fields in the order they are declared.
The `executor` makes the copies, each by the task that will run it, so that the buffers of
neighbouring replicas do not share cache lines.

[`thermalise!`](@ref) and [`measure!`](@ref) take a `Replicas` and an executor
([`SerialEx`](@ref), [`ThreadedEx`](@ref), [`DistributedEx`](@ref), [`MPIEx`](@ref)); `count` is data, any positive number. Thermalise
the replicas before measuring them: each pays for its own burn-in, which more replicas do not
shorten.
"""
struct Replicas{S <: System, M <: Tuple}
    systems::Vector{S}
    moves::Vector{M}
end

function Replicas(s::System, moves::Tuple; count::Integer, offset::Integer = 0, executor::AbstractExecutor = ThreadedEx())
    count >= 1 || throw(ArgumentError("count must be positive, got $count"))
    offset >= 0 || throw(ArgumentError("offset must be non-negative, got $offset"))
    cumulative_weights(moves)
    systems = Vector{typeof(s)}(undef, count)
    copies = Vector{typeof(moves)}(undef, count)
    base_seed = rng_seed(s)
    off = Int(offset)
    # Each replica is built by the task that will run it: the small buffers of neighbouring
    # replicas then lie apart in memory, not on one cache line.
    foreach_replica(r -> (systems[r] = reseeded(s, replica_seed(base_seed, off + r)); copies[r] = duplicate(moves)), executor, Int(count))
    return Replicas(systems, copies)
end

Base.length(r::Replicas) = length(r.systems)

check_invariants(r::Replicas) = all(check_invariants, r.systems)

"""
    thermalise!(r::Replicas; steps, executor = ThreadedEx())

[`thermalise!`](@ref) of every replica on its own, as for a single system: `steps` moves with
tuned sizes, left at their tuned sizes. Throws an `ArgumentError` for the conditions that
the method for a system throws on.
"""
function thermalise!(r::Replicas; steps::Integer, executor::AbstractExecutor = ThreadedEx())
    steps >= 0 || throw(ArgumentError("steps must be non-negative"))
    check_thermalise(first(r.systems), first(r.moves))
    thermalise_replicas!(r, Int(steps), executor)
    return nothing
end

function thermalise_replicas!(r::Replicas, steps::Int, executor::AbstractExecutor)
    run_thermalise!(r, steps, executor)
    return nothing
end

"""
    measure!(r::Replicas, observables; steps, every = 10, executor = ThreadedEx())

[`measure!`](@ref) of every replica on its own, as for a single system, into copies of
`observables` without samples, and then pool the copies into `observables` in the order of
the replicas ([`pool!`](@ref PathIntegralMonteCarlo.pool!)), so `estimate(observables[i])` is the estimate over
all replicas and `sample_count` their total. Pooling adds to what `observables` already
holds. The copies refer to the moves of their replica, so G-sector estimators are built with
the moves of the setup, whose [`OpenClose`](@ref) stands for that of every replica. Besides
the blocked error of the pooled blocks, [`replica_error`](@ref) gives the error from the spread of
the replica means. Throws an `ArgumentError` for the conditions that the method for a system
throws on. Returns `nothing`.
"""
function measure!(r::Replicas, observables::Tuple; steps::Integer, every::Integer = 10, executor::AbstractExecutor = ThreadedEx())
    return measure_replicas_entry!(r, observables, steps, every, executor)
end

function measure!(r::Replicas, observables::NamedTuple; steps::Integer, every::Integer = 10, executor::AbstractExecutor = ThreadedEx())
    return measure_replicas_entry!(r, observables, steps, every, executor)
end

function measure_replicas_entry!(r::Replicas, observables, steps::Integer, every::Integer, executor::AbstractExecutor)
    steps >= 0 || throw(ArgumentError("steps must be non-negative"))
    every >= 1 || throw(ArgumentError("every must be positive"))
    check_measure(first(r.systems), first(r.moves), values(fresh(observables, first(r.moves))))
    measure_replicas!(r, observables, Int(steps), Int(every), executor)
    return nothing
end

function measure_replicas!(r::Replicas, observables::Tuple, steps::Int, every::Int, executor::AbstractExecutor)
    return measure_replicas_impl!(r, observables, steps, every, executor)
end

function measure_replicas!(r::Replicas, observables::NamedTuple, steps::Int, every::Int, executor::AbstractExecutor)
    return measure_replicas_impl!(r, observables, steps, every, executor)
end

function measure_replicas_impl!(r::Replicas, observables, steps::Int, every::Int, executor::AbstractExecutor)
    first_part = fresh(observables, first(r.moves))
    parts = Vector{typeof(first_part)}(undef, length(r))
    parts[1] = first_part
    foreach_replica(i -> i > 1 && (parts[i] = fresh(observables, r.moves[i])), executor, length(r))
    run_measure!(r, parts, Int(steps), Int(every), executor)
    for part in parts
        pool!(observables, part)
    end
    return nothing
end

"""
    carlo_mc()

Return the `Carlo.AbstractMC` subtype implemented by the weak-dependency extension
`PIMCCarloExt` (ADR 0007). Load `Carlo` (`using Carlo`) first; throws an `ArgumentError`
otherwise.
"""
function carlo_mc()
    ext = Base.get_extension(@__MODULE__, :PIMCCarloExt)
    ext isa Module || throw(ArgumentError("load Carlo (`using Carlo`) to use the Carlo extension"))
    return ext.PIMCMC
end
