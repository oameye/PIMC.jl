"""
Continuous-space path integral Monte Carlo for bosons at finite temperature.

A [`System`](@ref) holds `N` imaginary-time worldlines of `M` beads in a periodic box in
either the [`Canonical`](@ref) or [`GrandCanonical`](@ref) ensemble, with an external
[`AbstractPotential`](@ref), a pair [`AbstractInteraction`](@ref) and an action
([`Primitive`](@ref), [`TakahashiImada`](@ref) or [`Chin`](@ref)). Moves ([`Displace`](@ref),
[`MultiTryDisplace`](@ref), [`EventChainDisplace`](@ref), [`Reshape`](@ref), [`Permute`](@ref),
and the worm moves [`OpenClose`](@ref), [`AdvanceRecede`](@ref), [`Swap`](@ref)) are applied
by [`thermalise!`](@ref) and [`measure!`](@ref), for a number of steps or until a stopping
rule [`Until`](@ref) holds. Independent [`Replicas`](@ref) run on [`SerialEx`](@ref),
[`ThreadedEx`](@ref), [`KernelEx`](@ref) or [`CheckerboardEx`](@ref); replica-exchange and
annealing workflows are provided by [`Tempering`](@ref), [`TemperingBatch`](@ref) and
[`anneal!`](@ref). Observables accumulate samples, and [`estimate`](@ref) and
[`distribution`](@ref) read them with autocorrelation-corrected errors.
"""
module PathIntegralMonteCarlo

using EnumX: @enumx
using LinearAlgebra: I, Symmetric, eigen, eigvals
using QuadGK: quadgk
using Random: Random, AbstractRNG, RandomDevice, Xoshiro
using SpecialFunctions: besselj0, bessely0

export System, nparticles, nslices, positions, permutation, timestep, rng_seed, Sector, sector
export worm_head, worm_tail, worm_gap
export NoPotential, HarmonicTrap, OpticalLattice, lattice_angles, StandingWaves
export NoInteraction, HarmonicInteraction, ContactInteraction, LiebLinigerInteraction, HardRodInteraction, InverseSquareInteraction, ScaledInteraction
export AzizPotential, HardCorePotential, TabulatedPairPotential, read_lammps_table, PairPotentialInteraction, PrimitivePairInteraction, CutoffMode
export EwaldCoulombInteraction, EwaldDipolarInteraction
export Primitive, TakahashiImada, Chin
export Canonical, GrandCanonical
export Displace, MultiTryDisplace, EventChainDisplace, Reshape, Permute, OpenClose, AdvanceRecede, Swap
export canonical_moves, worm_moves, move_size, sector_weight, acceptance_rate, attempts
export thermalise!, measure!, Until, to_sector!, sampling_interval, tune_chemical_potential!, chemical_potential
export ThermodynamicEnergy, VirialEnergy, CentroidVirialEnergy, Density, PairDistance, PairCorrelation, PermutationCycles, WindingNumber, WindingSuperfluidFraction, RotationalSuperfluidFraction
export ParticleNumber, Compressibility, luttinger_parameter
export Parameter, FreeEnergyDerivative, ParameterDerivative
export StructureFactor, GreensFunction, DensityITCF, MomentumShells, MomentumGrid, OneBodyDensityMatrix, CondensateFraction, RegionDensityMatrix, Cells, Shell, OscillatorBasis, natural_orbital, occupations, coherence
export estimate, distribution, sample_count, covariance
export Replicas, SerialEx, ThreadedEx, DistributedEx, MPIEx, KernelEx, CheckerboardEx, replica_error, carlo_mc
export Tempering, TemperingBatch, swap_rates, round_trips
export write_state, read_state!, save_state, load_state!, read_observables!, pool_state!, run_checkpointed!
export next_allocation
export anneal!, AnnealingResult

# Extension interface for user potentials, interactions and observables, and building blocks.
public AbstractPotential, AbstractInteraction, AbstractAction, AbstractEnsemble, AbstractMove, AbstractMomenta, BinningAccumulator, RatioAccumulator
public HistogramAccumulator, add_numerator!, add_denominator!, end_sample!
public AbstractExecutor, replica_seed, pool!
public potential, virial, potential_and_gradient!, hessian!, has_gradient, has_hessian, is_confining, is_rotation_invariant, cloud_size, check_dimension, periods, is_inversion_symmetric
public pair_action, pair_action_derivative, has_bead_terms, bead_term, bead_pair_action, bead_pair_action_derivative, is_anisotropic, bead_term_vec, has_vector_gradient, pair_value_and_gradient_vec, interaction_self_energy, pair_virial, pair_action_virial, has_pair_action_virial, pair_action_gradients, has_pair_action_gradients, pair_gradient, pair_hessian, link_geometry, interaction_range, has_virial, is_exact_propagator, prepare_interaction, ContactPropagator, InverseSquarePropagator, EwaldCoulomb, EwaldDipolar, scaled_besseli, scaled_besseli_slope
public AbstractPairPotential, pair_potential, pair_potential_derivative, pair_potential_second_derivative, core_radius, PairPotentialPropagator
public slice_weights, observe!, levy_bridge!, torus_log_propagator, check_invariants, is_applicable
public has_parameter_derivative, potential_parameter_derivative, potential_and_gradient_parameter_derivative!, hessian_parameter_derivative!, pair_action_parameter_derivative, has_pair_action_mixed_derivative, pair_action_mixed_derivative, pair_gradient_parameter_derivative, interaction_self_energy_parameter_derivative, action_parameter_derivative, has_observable_derivative, observable_sample_and_derivative
public uniform, normal, PhiloxStream, philox4x32
public Chains, ChainLayout, ChainFirst, ChainLast, HostLoop, chain, nchains

include("random.jl")
include("geometry.jl")
include("accumulator.jl")
include("potentials.jl")
include("interactions.jl")
include("inverse_square.jl")
include("pair_potentials.jl")
include("ewald.jl")
include("actions.jl")
include("system.jl")
include("pruning.jl")
include("moves.jl")
include("event_chain.jl")
include("observables.jl")
include("derivatives.jl")
include("run.jl")
include("replicas.jl")
include("tempering.jl")
include("state_io.jl")
include("adaptive.jl")
include("chains.jl")
include("checkerboard.jl")
include("population_annealing.jl")
include("gpu_tempering.jl")

end # module
