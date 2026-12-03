"""
Continuous-space path integral Monte Carlo for bosons at finite temperature.

A [`System`](@ref) holds `N` closed imaginary-time worldlines of `M` beads in a periodic
box, an external [`AbstractPotential`](@ref), a pair [`AbstractInteraction`](@ref) and an
action ([`Primitive`](@ref) or [`TakahashiImada`](@ref)).
Moves ([`Displace`](@ref), [`Reshape`](@ref), [`Permute`](@ref), and the worm moves
[`OpenClose`](@ref), [`AdvanceRecede`](@ref), [`Swap`](@ref)) are applied by
[`thermalise!`](@ref) and [`measure!`](@ref); observables accumulate samples, and
[`estimate`](@ref) and [`distribution`](@ref) read them with autocorrelation-corrected errors.
"""
module PIMC

using EnumX: @enumx
using QuadGK: quadgk
using Random: AbstractRNG, RandomDevice, Xoshiro
using SpecialFunctions: besselj0, bessely0

export System, nparticles, nslices, positions, permutation, timestep, rng_seed, Sector, sector
export worm_head, worm_tail, worm_gap
export NoPotential, HarmonicTrap, OpticalLattice, integer_lattice
export NoInteraction, HarmonicPair, ContactInteraction2D
export Primitive, TakahashiImada
export Displace, Reshape, Permute, OpenClose, AdvanceRecede, Swap
export canonical_moves, worm_moves, move_size, sector_weight, acceptance_ratio, attempts
export thermalise!, measure!
export ThermodynamicEnergy, VirialEnergy, Density, PairDistance, PermutationCycles, WindingNumber, WindingSuperfluidFraction, RotationalSuperfluidFraction
export estimate, distribution

# Extension interface for user potentials, interactions and observables, and building blocks.
public AbstractPotential, AbstractInteraction, AbstractAction, AbstractMove, BinningAccumulator, RatioAccumulator
public potential, virial, potential_and_gradient!, hessian!, supports_gradient, supports_hessian, confining, cloud_size, check_dimension, periods, inversion_symmetric
public pair_action, pair_action_derivative, pair_virial, hardcore_radius, interaction_range, supports_virial, exact_pair_propagator, prepare_interaction, ContactPropagator2D
public observe!, levy_bridge!, check_invariants

include("geometry.jl")
include("accumulator.jl")
include("potentials.jl")
include("interactions.jl")
include("actions.jl")
include("system.jl")
include("pruning.jl")
include("moves.jl")
include("observables.jl")
include("run.jl")

end # module
