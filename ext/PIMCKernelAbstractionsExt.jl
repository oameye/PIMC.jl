# The executor `KernelEx(backend)` on a device: one work-item per chain, each running the `sweep!` of
# the core on its chain. Adapt moves the storage of a `Chains` batch to the device and back; the
# kernel is the loop over chains and nothing else.
module PIMCKernelAbstractionsExt

using Adapt: Adapt, adapt
using KernelAbstractions: Backend, @index, @kernel, synchronize
using PIMC: PIMC, BinningAccumulator, CentroidVirialEnergy, Chains, Compressibility, ContactPropagator, Density, Displace,
    HistogramAccumulator, KernelEx, LocalWinding, OpticalLattice, PairDistance, PairPotentialPropagator,
    ParticleNumber, PermutationCycles, Permute, RatioAccumulator, Reshape, RotationalSuperfluidFraction,
    ScaledInteraction, ThermodynamicEnergy, VirialEnergy, WindingNumber, WindingSuperfluidFraction

Adapt.@adapt_structure Chains
Adapt.@adapt_structure OpticalLattice
Adapt.@adapt_structure ContactPropagator
Adapt.@adapt_structure PairPotentialPropagator
Adapt.@adapt_structure ScaledInteraction
Adapt.@adapt_structure PIMC.MoveStats
Adapt.@adapt_structure Displace
Adapt.@adapt_structure Reshape
Adapt.@adapt_structure Permute
Adapt.@adapt_structure BinningAccumulator
Adapt.@adapt_structure RatioAccumulator
Adapt.@adapt_structure HistogramAccumulator
Adapt.@adapt_structure ThermodynamicEnergy
Adapt.@adapt_structure VirialEnergy
Adapt.@adapt_structure CentroidVirialEnergy
Adapt.@adapt_structure Density
Adapt.@adapt_structure PairDistance
Adapt.@adapt_structure PermutationCycles
Adapt.@adapt_structure WindingNumber
Adapt.@adapt_structure WindingSuperfluidFraction
Adapt.@adapt_structure LocalWinding
Adapt.@adapt_structure RotationalSuperfluidFraction
Adapt.@adapt_structure ParticleNumber
Adapt.@adapt_structure Compressibility

# Steps of one move-kernel launch at most, so that no launch runs for long.
const LAUNCH_STEPS = 20_000

# Move kernel: runs `steps` Monte Carlo steps with no observable code inlined, compiled once
# per (potential, interaction, action, moves) regardless of what observables are measured.
@kernel function move_kernel!(b, cumulative, steps::Int, tune::Bool)
    c = @index(Global, Linear)
    PIMC.sweep!(PIMC.chain(b, c), PIMC.chain_moves(b, c), cumulative, steps, (), typemax(Int), tune)
end

# Observe kernel: evaluates one observable across all chains, keeping register usage low and
# avoiding monolithic compilation of moves + all observables together.
@kernel function observe_kernel!(b, observable)
    c = @index(Global, Linear)
    s = PIMC.chain(b, c)
    o = PIMC.chain_observable(observable, b.layout, c)
    PIMC.observes(o, PIMC.sector(s)) && PIMC.observe!(o, s)
end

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

# The batch goes to the device of the backend and comes back as host arrays.
PIMC.to_device(executor::KernelEx{<:Backend}, b::Chains) = adapt(executor.backend, b)
PIMC.to_host(::KernelEx{<:Backend}, b::Chains) = adapt(Array, b)

# Runs `steps` moves on `backend`. During measurement (`observe = true`), launches `move_kernel!`
# between sample points and `observe_kernel!` per observable at each sample point `every, 2*every, ...`,
# producing the same Markov chain and sample points as `sweep!`.
function PIMC.sweep_chains!(executor::KernelEx{<:Backend}, b::Chains, cumulative::Tuple, steps::Int, every::Int, tune::Bool, observe::Bool)
    backend = executor.backend
    n = PIMC.nchains(b)
    b_state = PIMC.without_observables(b)
    move! = move_kernel!(backend)
    if !observe
        done = 0
        while done < steps
            k = min(LAUNCH_STEPS, steps - done)
            move!(b_state, cumulative, k, tune; ndrange = n)
            done += k
        end
    else
        obs! = observe_kernel!(backend)
        done = 0
        while done < steps
            next_stop = min(steps, done + every)
            rem = next_stop - done
            while rem > 0
                k = min(LAUNCH_STEPS, rem)
                move!(b_state, cumulative, k, tune; ndrange = n)
                rem -= k
            end
            done = next_stop
            if done % every == 0
                launch_observables!(obs!, b_state, b.observables, n)
            end
        end
    end
    synchronize(backend)
    return nothing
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

end # module
