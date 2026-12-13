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

# Steps of one launch at most, so that no launch runs for long.
const LAUNCH_STEPS = 20_000

@kernel function sweep_kernel!(b, cumulative, steps::Int, every::Int, tune::Bool, observe::Bool)
    c = @index(Global, Linear)
    s = PIMC.chain(b, c)
    moves = PIMC.chain_moves(b, c)
    if observe
        PIMC.sweep!(s, moves, cumulative, steps, PIMC.chain_observables(b, c), every, tune)
    else
        PIMC.sweep!(s, moves, cumulative, steps, (), every, tune)
    end
end

# The batch goes to the device of the backend and comes back as host arrays.
PIMC.to_device(executor::KernelEx{<:Backend}, b::Chains) = adapt(executor.backend, b)
PIMC.to_host(::KernelEx{<:Backend}, b::Chains) = adapt(Array, b)

# A launch of `n` steps continues the chains exactly where the last one stopped, and samples
# stay `every` steps apart across launches because every launch but the last is a multiple of
# `every` long.
function PIMC.sweep_chains!(executor::KernelEx{<:Backend}, b::Chains, cumulative::Tuple, steps::Int, every::Int, tune::Bool, observe::Bool)
    backend = executor.backend
    kernel! = sweep_kernel!(backend)
    chunk = observe ? every * max(1, LAUNCH_STEPS ÷ every) : LAUNCH_STEPS
    done = 0
    while done < steps
        n = min(chunk, steps - done)
        kernel!(b, cumulative, n, every, tune, observe; ndrange = PIMC.nchains(b))
        done += n
    end
    synchronize(backend)
    return nothing
end

end # module
