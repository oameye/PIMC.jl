# inlined, compiled once per (potential, interaction, action, moves) regardless of observables.
@kernel function move_kernel!(b, cumulative, steps::Int, tune::Bool)
    c = @index(Global, Linear)
    PathIntegralMonteCarlo.sweep!(PathIntegralMonteCarlo.chain(b, c), PathIntegralMonteCarlo.chain_moves(b, c), cumulative, steps, (), typemax(Int), tune)
end

# ---------------------------------------------------------------------------------------------

function launch_moves!(backend, b_state, cumulative, k::Int, tune::Bool, n::Int, ::Val{1})
    move_kernel!(backend)(b_state, cumulative, k, tune; ndrange = n)
    return nothing
end

function launch_moves!(backend, b_state, cumulative, k::Int, tune::Bool, n::Int, ::Val{W}) where {W}
    mtr = has_multitry_move(b_state.moves)
    ec = has_event_chain_move(b_state.moves)
    move_workgroup_kernel!(backend, W)(b_state, cumulative, k, tune, Val(W), mtr, ec; ndrange = n * W)
    return nothing
end

# Observe kernel (one work-item per chain): evaluates one observable across all chains, keeping
# register usage low and avoiding monolithic compilation of moves + all observables together.
@kernel function observe_kernel!(b, observable)
    c = @index(Global, Linear)
    s = PathIntegralMonteCarlo.chain(b, c)
    o = PathIntegralMonteCarlo.chain_observable(observable, b.layout, c)
    PathIntegralMonteCarlo.observes(o, PathIntegralMonteCarlo.sector(s)) && PathIntegralMonteCarlo.observe!(o, s)
end


launch_observables!(backend, b_state, ::Tuple{}, ::Int, ::Val{1}) = nothing
launch_observables!(backend, b_state, ::Tuple{}, ::Int, ::Val{W}) where {W} = nothing
function launch_observables!(backend, b_state, observables::Tuple, n::Int, ::Val{1})
    observe_kernel!(backend)(b_state, first(observables); ndrange = n)
    return launch_observables!(backend, b_state, Base.tail(observables), n, Val(1))
end
function launch_observables!(backend, b_state, observables::Tuple, n::Int, ::Val{W}) where {W}
    launch_wg_observable!(backend, b_state, first(observables), n, Val(W))
    return launch_observables!(backend, b_state, Base.tail(observables), n, Val(W))
end

# The batch goes to the device of the backend and comes back as host arrays.
PathIntegralMonteCarlo.to_device(executor::KernelEx{<:Backend, <:ChainLayout, SingleDevice}, b::Chains) = adapt(executor.backend, b)
PathIntegralMonteCarlo.to_host(::KernelEx{<:Backend, <:ChainLayout, SingleDevice}, b::Chains) = adapt(Array, b)

# Runs `steps` moves on `backend` for a single compile-time lane width `W`, so Julia compiles
# only the requested kernel width instead of all seven workgroup sizes at once.
function sweep_chains_val!(executor::KernelEx{<:Backend, <:ChainLayout, SingleDevice}, b::Chains, cumulative::Tuple, steps::Int, every::Int, tune::Bool, observe::Bool, ::Val{W}) where {W}
    backend = executor.backend
    n = PathIntegralMonteCarlo.nchains(b)
    b_state = PathIntegralMonteCarlo.without_observables(b)
    if !observe
        done = 0
        while done < steps
            k = min(LAUNCH_STEPS, steps - done)
            launch_moves!(backend, b_state, cumulative, k, tune, n, Val(W))
            done += k
        end
    else
        done = 0
        while done < steps
            next_stop = min(steps, done + every)
            rem = next_stop - done
            while rem > 0
                k = min(LAUNCH_STEPS, rem)
                launch_moves!(backend, b_state, cumulative, k, tune, n, Val(W))
                rem -= k
            end
            done = next_stop
            if done % every == 0
                launch_observables!(backend, b_state, b.observables, n, Val(W))
            end
        end
    end
    synchronize(backend)
    return nothing
end

# Runs `steps` moves on `backend`. During measurement (`observe = true`), launches move kernels
# between sample points and `observe_kernel!` per observable at each sample point `every, 2*every, ...`,
# producing the same Markov chain and sample points as `sweep!`.
function PathIntegralMonteCarlo.sweep_chains!(executor::KernelEx{<:Backend, <:ChainLayout, SingleDevice}, b::Chains, cumulative::Tuple, steps::Int, every::Int, tune::Bool, observe::Bool)
    W = executor.lanes_per_chain
    (W == 1 || W == 2 || W == 4 || W == 8 || W == 16 || W == 32 || W == 64) ||
        throw(ArgumentError("unsupported lanes_per_chain = $W; supported values are 1, 2, 4, 8, 16, 32, 64"))
    return sweep_chains_val!(executor, b, cumulative, steps, every, tune, observe, Val(W))
end
