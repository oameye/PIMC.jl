# The executor `KernelEx(backend)` on a device: either one work-item per chain (`lanes_per_chain = 1`),
# running `sweep!` of the core on its chain, or one workgroup of `lanes_per_chain` lanes per chain,
# splitting the inner particle and pair-action loops across lanes and reducing in workgroup local memory.
# Adapt moves the storage of a `Chains` batch to the device and back.
module PIMCKernelAbstractionsExt

using Adapt: Adapt, adapt
using KernelAbstractions: Backend, @index, @kernel, @localmem, @synchronize, synchronize
using PathIntegralMonteCarlo: PathIntegralMonteCarlo, AdvanceRecede, BinningAccumulator, CentroidVirialEnergy, ChainLayout, Chains, CheckerboardEx,
    Compressibility, CondensateFraction, ContactPropagator, Density, DensityITCF, Displace, EventChainDisplace, FreeEnergyDerivative, GrandCanonical, GreensFunction,
    HistogramAccumulator, KernelEx, LocalWinding, MultiTryDisplace, OneBodyDensityMatrix, OpenClose,
    OpticalLattice, PairCorrelation, PairDistance, PairPotentialPropagator, ParameterDerivative, ParticleNumber, PermutationCycles, Permute,
    PrimitivePairInteraction, RatioAccumulator, RegionDensityMatrix, Reshape, RotationalSuperfluidFraction,
    ScaledInteraction, SingleDevice, StandingWaves, StructureFactor, Swap, TabulatedPairPotential, ThermodynamicEnergy, VirialEnergy, WindingNumber,
    WindingSuperfluidFraction

Adapt.@adapt_structure Chains
Adapt.@adapt_structure GrandCanonical
Adapt.@adapt_structure PathIntegralMonteCarlo.CheckerboardState
Adapt.@adapt_structure PathIntegralMonteCarlo.TemperingState
Adapt.@adapt_structure PathIntegralMonteCarlo.CellList
Adapt.@adapt_structure OpticalLattice
Adapt.@adapt_structure StandingWaves
Adapt.@adapt_structure ContactPropagator
Adapt.@adapt_structure PairPotentialPropagator
Adapt.@adapt_structure ScaledInteraction
Adapt.@adapt_structure TabulatedPairPotential
Adapt.@adapt_structure PrimitivePairInteraction
Adapt.@adapt_structure PathIntegralMonteCarlo.EwaldCoulomb
Adapt.@adapt_structure PathIntegralMonteCarlo.EwaldDipolar
Adapt.@adapt_structure PathIntegralMonteCarlo.MoveStats
Adapt.@adapt_structure PathIntegralMonteCarlo.SectorLedger
Adapt.@adapt_structure Displace
Adapt.@adapt_structure MultiTryDisplace
Adapt.@adapt_structure EventChainDisplace
Adapt.@adapt_structure Reshape
Adapt.@adapt_structure Permute
Adapt.@adapt_structure OpenClose
Adapt.@adapt_structure AdvanceRecede
Adapt.@adapt_structure Swap
Adapt.@adapt_structure BinningAccumulator
Adapt.@adapt_structure RatioAccumulator
Adapt.@adapt_structure HistogramAccumulator
Adapt.@adapt_structure PathIntegralMonteCarlo.EndCandidates
Adapt.@adapt_structure ThermodynamicEnergy
Adapt.@adapt_structure VirialEnergy
Adapt.@adapt_structure CentroidVirialEnergy
Adapt.@adapt_structure Density
Adapt.@adapt_structure PairCorrelation
Adapt.@adapt_structure PairDistance
Adapt.@adapt_structure PermutationCycles
Adapt.@adapt_structure WindingNumber
Adapt.@adapt_structure WindingSuperfluidFraction
Adapt.@adapt_structure LocalWinding
Adapt.@adapt_structure RotationalSuperfluidFraction
Adapt.@adapt_structure ParticleNumber
Adapt.@adapt_structure Compressibility
Adapt.@adapt_structure FreeEnergyDerivative
Adapt.@adapt_structure PathIntegralMonteCarlo.CentroidVirialTarget
Adapt.@adapt_structure ParameterDerivative
Adapt.@adapt_structure CondensateFraction
Adapt.@adapt_structure OneBodyDensityMatrix
Adapt.@adapt_structure PathIntegralMonteCarlo.PreparedOscillator
Adapt.@adapt_structure RegionDensityMatrix

function Adapt.adapt_structure(to, o::GreensFunction{S}) where {S}
    return GreensFunction{S}(
        adapt(to, o.worm), o.τ, o.L, o.volume,
        adapt(to, o.vectors), adapt(to, o.row), adapt(to, o.multiplicity), adapt(to, o.k),
        adapt(to, o.ends), adapt(to, o.head_waves), adapt(to, o.tail_waves), adapt(to, o.terms),
        adapt(to, o.profile),
    )
end

function Adapt.adapt_structure(to, o::DensityITCF{S}) where {S}
    return DensityITCF{S}(
        o.M, o.τ, o.L,
        adapt(to, o.vectors), adapt(to, o.row), adapt(to, o.multiplicity), adapt(to, o.q),
        adapt(to, o.waves), adapt(to, o.rho), adapt(to, o.terms),
        adapt(to, o.profile),
    )
end

function Adapt.adapt_structure(to, o::StructureFactor{S}) where {S}
    return StructureFactor{S}(
        o.L, o.M,
        adapt(to, o.vectors), adapt(to, o.row), adapt(to, o.multiplicity), adapt(to, o.q),
        adapt(to, o.partner), adapt(to, o.modes), adapt(to, o.waves), adapt(to, o.profile),
    )
end

# Steps of one move-kernel launch at most, so that no launch runs for long.
const LAUNCH_STEPS = 20_000

# Move kernel (one work-item per chain): runs `steps` Monte Carlo steps with no observable code

include("PIMCKernelAbstractionsExt/workgroup.jl")
include("PIMCKernelAbstractionsExt/chains.jl")
include("PIMCKernelAbstractionsExt/tempering.jl")
include("PIMCKernelAbstractionsExt/annealing.jl")
include("PIMCKernelAbstractionsExt/checkerboard.jl")

end # module
