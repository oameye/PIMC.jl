"""
Continuous-space path integral Monte Carlo for bosons at finite temperature.

A [`System`](@ref) holds `N` closed imaginary-time worldlines of `M` beads in a periodic
box, an external [`AbstractPotential`](@ref) and a pair [`AbstractInteraction`](@ref).
Moves ([`CenterOfMass`](@ref), [`Reshape`](@ref), [`Swap`](@ref), and the worm moves
[`OpenClose`](@ref), [`AdvanceRecede`](@ref), [`WormSwap`](@ref)) are applied by
[`thermalise!`](@ref) and [`run!`](@ref); measurements accumulate correlated-error
estimates in [`BinningAccumulator`](@ref)s.
"""
module PIMC

using EnumX: @enumx
using QuadGK: quadgk
using Random: AbstractRNG, RandomDevice, Xoshiro
using SpecialFunctions: besselj0, bessely0

export System, particle_count, bead_count, positions, imaginary_time_step, rng_seed, Sector, sector
export AbstractPotential, FreeSpace, HarmonicTrap, OpticalLattice, IntegerLattice
export AbstractInteraction, NoInteraction, HarmonicPair, ContactInteraction2D
export MonteCarloMove, CenterOfMass, Reshape, Swap, OpenClose, AdvanceRecede, WormSwap, move_size, sector_weight, acceptance_ratio, attempts
export thermalise!, run!
export BinningAccumulator, estimate
export Energy, VirialEnergy, Density, density, PairCorrelation, pair_distribution, PermutationCycles, cycle_distribution

# Extension interface for user potentials and interactions, and building blocks.
public potential, virial, confining, check_dimension
public pair_action, pair_action_derivative, pair_virial, hardcore_radius, interaction_range, supports_virial, prepare_interaction, ContactPropagator2D
public measure!, levy_bridge!, check_invariants

include("geometry.jl")
include("accumulator.jl")
include("potentials.jl")
include("interactions.jl")
include("system.jl")
include("pruning.jl")
include("moves.jl")
include("measurements.jl")
include("run.jl")

end # module
