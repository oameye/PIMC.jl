# Population annealing kernels: evaluate exact finite-M log-weights and gather resampled
# configurations with cache refresh on the device.
@kernel function pa_weights_kernel!(logw, b, τ_new::Float64)
    c = @index(Global, Linear)
    logw[c] = PIMC.log_weight_ratio(PIMC.chain(b, c), τ_new)
end

@kernel function pa_resample_kernel!(b, r_buf, next_buf, parents)
    c = @index(Global, Linear)
    PIMC.copy_chain_positions!(b, r_buf, next_buf, c, parents[c])
    PIMC.refresh_caches!(PIMC.chain(b, c))
end

launch_observables!(obs!, b_state, ::Tuple{}, ::Int) = nothing
function launch_observables!(obs!, b_state, observables::Tuple, n::Int)
    obs!(b_state, first(observables); ndrange = n)
    return launch_observables!(obs!, b_state, Base.tail(observables), n)
end


function PIMC.pa_log_weights!(executor::KernelEx{<:Backend}, logw::Vector{Float64}, b::Chains, τ_new::Float64)
    backend = executor.backend
    n = PIMC.nchains(b)
    logw_dev = similar(b.counters.rng, Float64)
    pa_weights_kernel!(backend)(logw_dev, PIMC.without_observables(b), τ_new; ndrange = n)
    synchronize(backend)
    copyto!(logw, adapt(Array, logw_dev))
    return logw
end

function PIMC.pa_resample_chains!(executor::KernelEx{<:Backend}, b::Chains, r_buf, next_buf, parents::Vector{Int})
    backend = executor.backend
    n = PIMC.nchains(b)
    copyto!(r_buf, b.arrays.r)
    copyto!(next_buf, b.arrays.next)
    parents_dev = adapt(backend, parents)
    pa_resample_kernel!(backend)(PIMC.without_observables(b), r_buf, next_buf, parents_dev; ndrange = n)
    synchronize(backend)
    return nothing
end
