"""
    AbstractPotential

External one-body potential. A subtype implements

- `potential(V, x::AbstractVector{Float64}) -> Float64`, the value V(x);
- `virial(V, x::AbstractVector{Float64}) -> Float64`, x·∇V(x), used by [`VirialEnergy`](@ref);
- optionally `confining(V) = true` for a potential that confines the particles, which enables
  [`VirialEnergy`](@ref);
- optionally `cloud_size(V, λ, β)`, the width of the thermal cloud of one particle, from which
  a [`System`](@ref) chooses where its worldlines start;
- optionally `check_dimension(V, dim)`, throwing an `ArgumentError` for unsupported `dim`.

`System` is parameterised on the potential type, so evaluation is statically dispatched.
"""
abstract type AbstractPotential end

"""
    potential(V::AbstractPotential, x::AbstractVector{Float64}) -> Float64

The value V(x) at one bead. Required for every [`AbstractPotential`](@ref).
"""
function potential end

"""
    virial(V::AbstractPotential, x::AbstractVector{Float64}) -> Float64

x·∇V(x) at one bead, used by [`VirialEnergy`](@ref). Required for every
[`AbstractPotential`](@ref).
"""
function virial end

"""
    confining(V::AbstractPotential) -> Bool

Whether `V` confines the particles, so that the virial theorem behind
[`VirialEnergy`](@ref) holds. Default `false`.
"""
confining(::AbstractPotential) = false

"""
    cloud_size(V::AbstractPotential, λ, β) -> Float64

Standard deviation of one coordinate of a single particle in `V` at inverse temperature `β`
and kinetic scale `λ`, or `Inf` (the default) when `V` does not confine. A [`System`](@ref)
starts its worldlines within three cloud sizes of the origin.
"""
cloud_size(::AbstractPotential, ::Float64, ::Float64) = Inf

"""
    check_dimension(V::AbstractPotential, dim)

Throw an `ArgumentError` if `V` is not defined in `dim` dimensions. Called by the
[`System`](@ref) constructor; the default accepts.
"""
check_dimension(::AbstractPotential, ::Int) = nothing

"""Zero potential."""
struct NoPotential <: AbstractPotential end

potential(::NoPotential, x::AbstractVector{Float64}) = 0.0
virial(::NoPotential, x::AbstractVector{Float64}) = 0.0

"""
    HarmonicTrap(k)

Isotropic trap V(x) = k|x|²/2. With λ = ħ²/2m = 1/2 the trap frequency is √k.
"""
struct HarmonicTrap <: AbstractPotential
    k::Float64
    HarmonicTrap(k::Real) = isfinite(k) ? new(Float64(k)) : throw(ArgumentError("k must be finite"))
end

confining(V::HarmonicTrap) = V.k > 0
# ⟨x²⟩ = (ħ/2mω) coth(βħω/2) with ħω = √(2λk) and ħ/mω = √(2λ/k)
cloud_size(V::HarmonicTrap, λ::Float64, β::Float64) =
    V.k > 0 && λ > 0 && β > 0 ? sqrt(sqrt(2λ / V.k) / (2 * tanh(β * sqrt(2λ * V.k) / 2))) : Inf
potential(V::HarmonicTrap, x::AbstractVector{Float64}) = 0.5 * V.k * sum(abs2, x)
virial(V::HarmonicTrap, x::AbstractVector{Float64}) = V.k * sum(abs2, x)

"""
Beam configurations of the Integer Lattice Method: `Square` (four beams, Z[ζ₄] norm 1),
and the ring lattices of Z[ζ₄] with field norms 25 and 65 (arXiv:2406.03959, Ch. 3).
"""
@enumx IntegerLattice Square N25 N65

function beam_angles(lattice::IntegerLattice.T)
    lattice == IntegerLattice.Square && return [2π * k / 4 for k in 0:3]
    lattice == IntegerLattice.N25 && return [
        2.214297435588181, 0.9272952180016122, -0.6435011087932844, 0.6435011087932844,
        -2.498091544796509, 3.141592653589793, 2.498091544796509, 0.0,
        1.5707963267948966, -2.2142974355881813, -1.5707963267948968, -0.9272952180016123,
    ]
    return [
        0.5191461142465229, 1.695151321341658, -0.12435499454676144, -1.4464413322481353,
        2.0899424410414196, 2.62244653934327, 0.12435499454676144, -1.0516502125483738,
        -1.695151321341658, 1.446441332248135, -2.0899424410414196, -3.017237659043032,
        -0.5191461142465229, 3.017237659043032, -2.62244653934327, 1.0516502125483738,
    ]
end

"""
    OpticalLattice(depth, angles; scale = 1.0)
    OpticalLattice(depth, lattice::IntegerLattice.T; scale = 1.0)

Two-dimensional interference pattern of plane waves with wave vectors 2π·scale·(sin a, cos a)
for each beam angle `a`, normalised to unit peak intensity:
V(x) = depth · |Σⱼ exp(i kⱼ·x)|² / n². A negative `depth` attracts atoms to the intensity maxima.
"""
struct OpticalLattice <: AbstractPotential
    depth::Float64
    kx::Vector{Float64}
    ky::Vector{Float64}
    function OpticalLattice(depth::Float64, kx::Vector{Float64}, ky::Vector{Float64})
        axes(kx) == axes(ky) || throw(ArgumentError("kx and ky need one entry per beam"))
        return new(depth, kx, ky)
    end
end

function OpticalLattice(depth::Real, angles::AbstractVector{<:Real}; scale::Real = 1.0)
    isempty(angles) && throw(ArgumentError("an optical lattice needs at least one beam"))
    isfinite(depth) && all(isfinite, angles) || throw(ArgumentError("depth and angles must be finite"))
    0 < scale < Inf || throw(ArgumentError("scale must be positive and finite"))
    return OpticalLattice(Float64(depth), [2π * scale * sin(a) for a in angles], [2π * scale * cos(a) for a in angles])
end
OpticalLattice(depth::Real, lattice::IntegerLattice.T; scale::Real = 1.0) = OpticalLattice(depth, beam_angles(lattice); scale)

function check_dimension(::OpticalLattice, dim::Int)
    dim == 2 || throw(ArgumentError("OpticalLattice is two-dimensional, got dim = $dim"))
    return nothing
end

function lattice_amplitudes(V::OpticalLattice, x::AbstractVector{Float64})
    s, c = 0.0, 0.0
    x1, x2 = x[1], x[2]
    @inbounds for j in eachindex(V.kx) # bounds: the constructor gives kx and ky equal axes
        sφ, cφ = sincos(V.kx[j] * x1 + V.ky[j] * x2)
        s += sφ
        c += cφ
    end
    n = length(V.kx)
    return s / n, c / n
end

function potential(V::OpticalLattice, x::AbstractVector{Float64})
    s, c = lattice_amplitudes(V, x)
    return V.depth * (s * s + c * c)
end

function virial(V::OpticalLattice, x::AbstractVector{Float64})
    s, c = lattice_amplitudes(V, x)
    n = length(V.kx)
    # x·∇I = 2s (x·∇s) + 2c (x·∇c) with x·∇s = Σ cos φⱼ (kⱼ·x)/n and x·∇c = -Σ sin φⱼ (kⱼ·x)/n
    xds, xdc = 0.0, 0.0
    x1, x2 = x[1], x[2]
    @inbounds for j in eachindex(V.kx) # bounds: the constructor gives kx and ky equal axes
        φ = V.kx[j] * x1 + V.ky[j] * x2
        sφ, cφ = sincos(φ)
        xds += cφ * φ
        xdc -= sφ * φ
    end
    return V.depth * 2 * (s * xds + c * xdc) / n
end
