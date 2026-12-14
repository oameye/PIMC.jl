# inlined, compiled once per (potential, interaction, action, moves) regardless of observables.
@kernel function move_kernel!(b, cumulative, steps::Int, tune::Bool)
    c = @index(Global, Linear)
    PIMC.sweep!(PIMC.chain(b, c), PIMC.chain_moves(b, c), cumulative, steps, (), typemax(Int), tune)
end

# ---------------------------------------------------------------------------------------------

function launch_moves!(backend, b_state, cumulative, k::Int, tune::Bool, n::Int, W::Int)
    mtr = has_multitry_move(b_state.moves)
    ec = has_event_chain_move(b_state.moves)
    if W == 1
        move_kernel!(backend)(b_state, cumulative, k, tune; ndrange = n)
    elseif W == 32
        move_workgroup_kernel!(backend, 32)(b_state, cumulative, k, tune, Val(32), mtr, ec; ndrange = n * 32)
    elseif W == 16
        move_workgroup_kernel!(backend, 16)(b_state, cumulative, k, tune, Val(16), mtr, ec; ndrange = n * 16)
    elseif W == 64
        move_workgroup_kernel!(backend, 64)(b_state, cumulative, k, tune, Val(64), mtr, ec; ndrange = n * 64)
    elseif W == 8
        move_workgroup_kernel!(backend, 8)(b_state, cumulative, k, tune, Val(8), mtr, ec; ndrange = n * 8)
    elseif W == 4
        move_workgroup_kernel!(backend, 4)(b_state, cumulative, k, tune, Val(4), mtr, ec; ndrange = n * 4)
    elseif W == 2
        move_workgroup_kernel!(backend, 2)(b_state, cumulative, k, tune, Val(2), mtr, ec; ndrange = n * 2)
    else
        throw(ArgumentError("unsupported lanes_per_chain = $W; supported values are 1, 2, 4, 8, 16, 32, 64"))
    end
    return nothing
end

# Observe kernel (one work-item per chain): evaluates one observable across all chains, keeping
# register usage low and avoiding monolithic compilation of moves + all observables together.
@kernel function observe_kernel!(b, observable)
    c = @index(Global, Linear)
    s = PIMC.chain(b, c)
    o = PIMC.chain_observable(observable, b.layout, c)
    PIMC.observes(o, PIMC.sector(s)) && PIMC.observe!(o, s)
end


launch_observables!(backend, b_state, ::Tuple{}, ::Int, ::Int) = nothing
function launch_observables!(backend, b_state, observables::Tuple, n::Int, W::Int)
    launch_observable!(backend, b_state, first(observables), n, W)
    return launch_observables!(backend, b_state, Base.tail(observables), n, W)
end

# The batch goes to the device of the backend and comes back as host arrays.
PIMC.to_device(executor::KernelEx{<:Backend}, b::Chains) = adapt(executor.backend, b)
PIMC.to_host(::KernelEx{<:Backend}, b::Chains) = adapt(Array, b)

# Runs `steps` moves on `backend`. During measurement (`observe = true`), launches move kernels
# between sample points and `observe_kernel!` per observable at each sample point `every, 2*every, ...`,
# producing the same Markov chain and sample points as `sweep!`.
function PIMC.sweep_chains!(executor::KernelEx{<:Backend}, b::Chains, cumulative::Tuple, steps::Int, every::Int, tune::Bool, observe::Bool)
    backend = executor.backend
    n = PIMC.nchains(b)
    W = executor.lanes_per_chain
    b_state = PIMC.without_observables(b)
    if !observe
        done = 0
        while done < steps
            k = min(LAUNCH_STEPS, steps - done)
            launch_moves!(backend, b_state, cumulative, k, tune, n, W)
            done += k
        end
    else
        done = 0
        while done < steps
            next_stop = min(steps, done + every)
            rem = next_stop - done
            while rem > 0
                k = min(LAUNCH_STEPS, rem)
                launch_moves!(backend, b_state, cumulative, k, tune, n, W)
                rem -= k
            end
            done = next_stop
            if done % every == 0
                launch_observables!(backend, b_state, b.observables, n, W)
            end
        end
    end
    synchronize(backend)
    return nothing
end
