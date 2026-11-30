module PIMC

using DataStructures: Queue
using Distances: PeriodicEuclidean
using Interpolations: BSpline, Linear, interpolate, scale
using LinearAlgebra: dot, norm
using NearestNeighbors: BallTree, inrange, nn
using Optim: minimizer, optimize
using QuadGK: quadgk
using Roots: Bisection, find_zero
using SpecialFunctions: besselj0, bessely0
using StatsBase: Weights, sample

# Simulation
export System, run!, build_prop_int, acceptance

# Updates
export Update, SingleCenterOfMass, PolymerCenterOfMass, ReshapeLinear, ReshapeSwapLinear

# Measurements
export Measurement, ZMeasurement, Density, Energy

# Building blocks used by the example scripts; public but not exported
public Worldline, Particle, Coord, levy!, distance, teleport, update_nnbins!, apply!
public Counter, Step, NumbOfSlices, subcycle, pcycle

include("types.jl")
include("utils.jl")
include("propagator.jl")
include("system.jl")
include("nearest_neighbours.jl")
include("updates/helper.jl")
include("updates/com.jl")
include("updates/reshape.jl")
include("measurement.jl")
include("simulation.jl")

end # module
