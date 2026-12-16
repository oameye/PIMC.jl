# Population annealing kernels: evaluate exact finite-M log-weights and gather resampled
# configurations with cache refresh on the device.
@kernel function pa_weights_kernel!(logw, b, τ_new::Float64)
    c = @index(Global, Linear)
    logw[c] = PathIntegralMonteCarlo.log_weight_ratio(PathIntegralMonteCarlo.chain(b, c), τ_new)
end

@kernel function pa_resample_kernel!(b, r_buf, next_buf, parents)
    c = @index(Global, Linear)
    PathIntegralMonteCarlo.copy_chain_positions!(b, r_buf, next_buf, c, parents[c])
    PathIntegralMonteCarlo.rebuild_caches!(PathIntegralMonteCarlo.chain(b, c))
end


function PathIntegralMonteCarlo.pa_log_weights!(executor::KernelEx{<:Backend, <:ChainLayout, SingleDevice}, logw::Vector{Float64}, b::Chains, τ_new::Float64)
    backend = executor.backend
    n = PathIntegralMonteCarlo.nchains(b)
    logw_dev = similar(b.counters.rng, Float64)
    pa_weights_kernel!(backend)(logw_dev, PathIntegralMonteCarlo.without_observables(b), τ_new; ndrange = n)
    synchronize(backend)
    copyto!(logw, adapt(Array, logw_dev))
    return logw
end

function PathIntegralMonteCarlo.pa_resample_chains!(executor::KernelEx{<:Backend, <:ChainLayout, SingleDevice}, b::Chains, r_buf, next_buf, parents::Vector{Int})
    backend = executor.backend
    n = PathIntegralMonteCarlo.nchains(b)
    copyto!(r_buf, b.arrays.r)
    copyto!(next_buf, b.arrays.next)
    parents_dev = adapt(backend, parents)
    pa_resample_kernel!(backend)(PathIntegralMonteCarlo.without_observables(b), r_buf, next_buf, parents_dev; ndrange = n)
    synchronize(backend)
    return nothing
end
