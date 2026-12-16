PathIntegralMonteCarlo.to_device(executor::KernelEx{<:Backend, <:ChainLayout, SingleDevice}, ts::PathIntegralMonteCarlo.TemperingState) = adapt(executor.backend, ts)
PathIntegralMonteCarlo.to_host(::KernelEx{<:Backend, <:ChainLayout, SingleDevice}, ts::PathIntegralMonteCarlo.TemperingState) = adapt(Array, ts)

# DEO parallel-tempering swap kernel: one work-item per active disjoint pair (l, k) <-> (l, k + 1).
@kernel function deo_swap_kernel!(b, ts, parity::Int, npairs::Int)
    idx = @index(Global, Linear)
    l = (idx - 1) ÷ npairs + 1
    p = (idx - 1) % npairs + 1
    k = 2 * p - 1 + parity
    PathIntegralMonteCarlo.deo_swap_pair!(b, ts, l, k)
end


# Runs a full GPU-resident tempering run (moves, observations, and DEO swaps) on `backend`
# with zero host-device transfers during the loop and a single synchronization at the end.
function PathIntegralMonteCarlo.tempering_loop!(
        executor::KernelEx{<:Backend, <:ChainLayout, SingleDevice}, b::Chains, ts::PathIntegralMonteCarlo.TemperingState, cumulative::Tuple,
        steps::Int, every::Int, swap_every::Int, tune::Bool, observe::Bool, parity::Int,
    )
    backend = executor.backend
    n = PathIntegralMonteCarlo.nchains(b)
    b_state = PathIntegralMonteCarlo.without_observables(b)
    move! = move_kernel!(backend)
    swap! = deo_swap_kernel!(backend)
    done = 0
    next_obs = observe ? every : typemax(Int)
    next_swap = swap_every
    while done < steps
        next_stop = min(steps, min(next_obs, next_swap))
        rem = next_stop - done
        while rem > 0
            k = min(LAUNCH_STEPS, rem)
            move!(b_state, cumulative, k, tune; ndrange = n)
            rem -= k
        end
        done = next_stop
        if observe && done == next_obs
            launch_observables!(backend, b_state, b.observables, n, Val(1))
            next_obs += every
        end
        if done == next_swap
            npairs = PathIntegralMonteCarlo.deo_pair_count(ts.K, parity)
            if npairs > 0
                swap!(b_state, ts, parity, npairs; ndrange = ts.L * npairs)
            end
            parity = 1 - parity
            next_swap += swap_every
        end
    end
    synchronize(backend)
    return parity
end
