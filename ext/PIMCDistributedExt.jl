# DistributedEx: each replica of a call goes to a worker process, runs there and comes back
# (docs/architecture/decisions/0088-distributed-executor.md). Trimming does not cover this
# module: the calls to workers are dynamic.
module PIMCDistributedExt

using Distributed: ProcessExitedException, myid, procs, remotecall_fetch
using PathIntegralMonteCarlo: PathIntegralMonteCarlo, DistributedEx

# The workers of a call, checked where the call enters: at call time all of them unless the
# executor lists some, none of them the caller itself, and every one with PIMC loaded.
function call_workers(executor::DistributedEx)
    available = filter(!=(myid()), procs())
    explicit = !isempty(executor.workers)
    pids = explicit ? executor.workers : available
    isempty(pids) && throw(ArgumentError("DistributedEx needs worker processes: run `addprocs` first"))
    allunique(pids) || throw(ArgumentError("the workers of a DistributedEx must be distinct, got $pids"))
    live = Int[]
    for pid in pids
        pid in available || throw(ArgumentError("worker $pid does not exist or is the calling process, the workers are $available"))
        loaded = try
            remotecall_fetch(Base.root_module_exists, pid, Base.PkgId(PathIntegralMonteCarlo))
        catch e
            (!explicit && lost(pid, e)) && continue
            rethrow()
        end
        loaded || throw(ArgumentError("worker $pid has not loaded PathIntegralMonteCarlo: run `@everywhere using PathIntegralMonteCarlo` before the call"))
        push!(live, pid)
    end
    isempty(live) && throw(ErrorException("every worker of the DistributedEx exited before the call began"))
    return live
end

# True when the failure of a call on `pid` is the loss of the worker, not an error of the replica.
lost(pid::Int, e) = e isa ProcessExitedException || !(pid in procs())

# `f(payload(r)...)` on a worker for every replica `r = 1, ..., count`, the replicas taken in
# order by whichever worker is free, and the results in the order of the replicas. A worker
# lost during its call leaves the replica to the others, and the call throws only when no
# worker is left, or when a replica throws: the first such error is rethrown after the
# running calls have ended.
function on_workers(f::F, payload::P, count::Int, pids::Vector{Int}) where {F, P}
    results = Vector{Any}(undef, count)
    pending = collect(1:count)
    errors = Any[]
    in_flight = Ref(0)
    wake = Condition()
    @sync for pid in pids
        @async while isempty(errors)
            if isempty(pending)
                in_flight[] == 0 && break
                wait(wake)
                continue
            end
            r = popfirst!(pending)
            in_flight[] += 1
            try
                results[r] = remotecall_fetch(f, pid, payload(r)...)
            catch e
                in_flight[] -= 1
                if lost(pid, e)
                    pushfirst!(pending, r)
                    notify(wake)
                    break
                end
                push!(errors, e)
                notify(wake)
            else
                in_flight[] -= 1
                notify(wake)
            end
        end
    end
    isempty(errors) || throw(first(errors))
    isempty(pending) || throw(ErrorException("every worker of the DistributedEx exited with $(length(pending)) replicas left to run"))
    return results
end

function PathIntegralMonteCarlo.run_thermalise!(r, steps::Int, executor::DistributedEx)
    pids = call_workers(executor)
    results = on_workers(PathIntegralMonteCarlo.thermalised, i -> ((r.systems[i], r.moves[i]), steps), length(r), pids)
    for (i, (s, moves)) in enumerate(results)
        r.systems[i], r.moves[i] = s, moves
    end
    return nothing
end

function PathIntegralMonteCarlo.run_measure!(r, parts, steps::Int, every::Int, executor::DistributedEx)
    pids = call_workers(executor)
    results = on_workers(PathIntegralMonteCarlo.measured, i -> ((r.systems[i], r.moves[i], parts[i]), steps, every), length(r), pids)
    for (i, (s, moves, part)) in enumerate(results)
        r.systems[i], r.moves[i], parts[i] = s, moves, part
    end
    return nothing
end

end
