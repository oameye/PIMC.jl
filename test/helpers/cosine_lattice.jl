# A one-dimensional periodic potential built only through the documented `AbstractPotential`
# interface, which the files that use it also exercise.
using PathIntegralMonteCarlo

"""V(x) = -depth cos²(πx/a): wells of the given depth at the multiples of the period `a`."""
struct CosineLattice <: PathIntegralMonteCarlo.AbstractPotential
    depth::Float64
    period::Float64
end

PathIntegralMonteCarlo.potential(V::CosineLattice, x::AbstractVector{Float64}) = -V.depth * cospi(x[1] / V.period)^2
# x·∇V with dV/dx = (π depth/a) sin(2πx/a)
PathIntegralMonteCarlo.virial(V::CosineLattice, x::AbstractVector{Float64}) = x[1] * π * V.depth / V.period * sinpi(2 * x[1] / V.period)
PathIntegralMonteCarlo.has_gradient(::CosineLattice) = true
function PathIntegralMonteCarlo.potential_and_gradient!(g::AbstractVector{Float64}, V::CosineLattice, x::AbstractVector{Float64})
    g[1] = π * V.depth / V.period * sinpi(2 * x[1] / V.period)
    return PathIntegralMonteCarlo.potential(V, x)
end
PathIntegralMonteCarlo.check_dimension(::CosineLattice, dim::Int) =
    dim == 1 ? nothing : throw(ArgumentError("CosineLattice is one-dimensional, got dim = $dim"))
