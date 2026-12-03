"""
    AbstractPotential

External one-body potential. A subtype implements

- `potential(V, x::AbstractVector{Float64}) -> Float64`, the value V(x);
- `virial(V, x::AbstractVector{Float64}) -> Float64`, x·∇V(x), used by [`VirialEnergy`](@ref);
- optionally `confining(V) = true` for a potential that confines the particles, which enables
  [`VirialEnergy`](@ref) and halves the largest worm gap of [`worm_moves`](@ref);
- optionally `cloud_size(V, λ, β)`, the width of the thermal cloud of one particle, from which
  a [`System`](@ref) chooses where its worldlines start;
- optionally `check_dimension(V, dim)`, throwing an `ArgumentError` for unsupported `dim`;
- optionally `periods(V)`, the periods of a potential that repeats along the box axes, which
  the periodic box of a [`System`](@ref) must fit.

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
[`VirialEnergy`](@ref) holds. [`worm_moves`](@ref) then opens worms of at most half the
worldline, because a worm short of most of its worldline would spread beyond the thermal
cloud. Default `false`.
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

"""
    periods(V::AbstractPotential) -> Vector{Float64}

The periods of `V` along the box axes, which the periodic box of a [`System`](@ref) must fit.
Either empty (the default), when `V` puts no condition on the box, or one entry per axis:
entry `d` is the smallest p > 0 with V(x + p e_d) = V(x) for every x, `0.0` when `V` does not
vary along axis `d` (every box fits), and `Inf` when `V` has no period along it (no box fits).
A `System` of side `L` requires `L` to be a whole multiple of every entry, since otherwise the
periodic boundary cuts the potential with a seam.
"""
periods(::AbstractPotential) = Float64[]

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
    integer_lattice(n) -> Vector{Float64}

Beam angles of the Integer Lattice Method (arXiv:2406.03959, Ch. 3) for field norm `n`: one
beam for every Gaussian integer p + iq with p² + q² = n, at the angle whose wave vector
points along (p, q). `n = 1` is the square lattice of four beams; `n = 25` and `n = 65`
give the ring lattices of twelve and sixteen beams. Throws an `ArgumentError` when `n` is
not a sum of two squares. Pass the result to [`OpticalLattice`](@ref).
"""
function integer_lattice(n::Integer)
    n >= 1 || throw(ArgumentError("the field norm must be positive, got $n"))
    r = isqrt(n)
    angles = [atan(p, q) for p in (-r):r for q in (-r):r if p^2 + q^2 == n]
    isempty(angles) && throw(ArgumentError("$n is not a sum of two squares, so no beam lies on its circle"))
    return angles
end

"""
    OpticalLattice(depth, angles; scale = 1.0)

Two-dimensional interference pattern of plane waves with wave vectors 2π·scale·(sin a, cos a)
for each beam angle `a`, normalised to unit peak intensity:
V(x) = depth · |Σⱼ exp(i kⱼ·x)|² / n². A negative `depth` attracts atoms to the intensity maxima.
[`integer_lattice`](@ref) gives the beam angles of the lattices of the Integer Lattice Method.

    OpticalLattice(depth, kx, ky)

The same pattern from the wave vectors (kx[j], ky[j]) of the beams; the vectors are copied.

`V` repeats along a box axis only when the components of the wave-vector differences along it
are commensurate; [`periods`](@ref PIMC.periods) reports the periods, √n along both axes for
`integer_lattice(n)` at `scale = 1` (5 for n = 25, √65 for n = 65). A beam set without a
period along an axis, such as five beams at 72°, fits no periodic box.

When every beam has a partner whose wave vector is its negative to within rounding (eight
units in the last place of |k|), the partner is taken as exactly opposite and the pattern is
evaluated as (2 Σ cos(kⱼ·x))² over one beam of each pair, which is what
[`inversion_symmetric`](@ref PIMC.inversion_symmetric) reports. Every lattice of
[`integer_lattice`](@ref) is of this kind. Any other beam set is summed in full.
"""
struct OpticalLattice <: AbstractPotential
    depth::Float64
    kx::Vector{Float64}    # the beams that are summed: all of them, or one of each ±k pair
    ky::Vector{Float64}
    nbeams::Int
    paired::Bool           # every beam has a partner at -k, and kx, ky hold one of each pair
    function OpticalLattice(depth::Float64, kx::Vector{Float64}, ky::Vector{Float64})
        axes(kx) == axes(ky) || throw(ArgumentError("kx and ky need one entry per beam"))
        half = inversion_half(kx, ky)
        isempty(half) && return new(depth, copy(kx), copy(ky), length(kx), false)
        return new(depth, kx[half], ky[half], length(kx), true)
    end
end

"""
    inversion_symmetric(V::OpticalLattice) -> Bool

Whether every beam of `V` has a partner at the opposite wave vector, so that `V` is
evaluated over one beam of each pair (see [`OpticalLattice`](@ref)).
"""
inversion_symmetric(V::OpticalLattice) = V.paired

# Indices of one beam from every pair (k, -k), or none when some beam has no partner. A lattice
# with inversion symmetry has Σ exp(i k·x) = 2 Σ cos(k·x) over these, which halves the work
# and needs no sine. Two wave vectors count as opposite when their sum is within eight units
# in the last place of their length, the rounding of the sines and cosines that built them;
# each beam takes the first free partner in the order given.
function inversion_half(kx::Vector{Float64}, ky::Vector{Float64})
    half, taken = Int[], fill(false, length(kx))
    for i in eachindex(kx)
        taken[i] && continue
        tol = 8 * eps(hypot(kx[i], ky[i]))
        j = 0
        for k in eachindex(kx)
            k != i && !taken[k] && abs(kx[k] + kx[i]) <= tol && abs(ky[k] + ky[i]) <= tol && (j = k; break)
        end
        j == 0 && return Int[]
        taken[i] = taken[j] = true
        push!(half, i)
    end
    return half
end

function OpticalLattice(depth::Real, angles::AbstractVector{<:Real}; scale::Real = 1.0)
    isempty(angles) && throw(ArgumentError("an optical lattice needs at least one beam"))
    isfinite(depth) && all(isfinite, angles) || throw(ArgumentError("depth and angles must be finite"))
    0 < scale < Inf || throw(ArgumentError("scale must be positive and finite"))
    return OpticalLattice(Float64(depth), [2π * scale * sin(a) for a in angles], [2π * scale * cos(a) for a in angles])
end

# V is Σᵢⱼ exp(i(kᵢ - kⱼ)·x) times depth/n², a sum of Fourier components at the wave-vector
# differences with positive coefficients, so V(x + p e_d) = V(x) for every x exactly when
# (kᵢ - kⱼ)_d p ∈ 2πℤ for every pair. The smallest such p is 2π over the greatest common
# divisor g of these components; the differences from one beam generate all of them. g is
# found by Euclid's algorithm on reals: components below 10⁻⁹ |k|max count as zero (their
# rounding), and a g below 10⁻⁶ |k|max, a period beyond a million wavelengths, is taken as
# none, as for an irrational ratio of components.
function periods(V::OpticalLattice)
    V.depth == 0 && return Float64[]
    kx, ky = V.paired ? ([V.kx; -V.kx], [V.ky; -V.ky]) : (V.kx, V.ky)
    kmax = maximum(hypot.(kx, ky))
    return [axis_period(kx, kmax), axis_period(ky, kmax)]
end

function axis_period(k::Vector{Float64}, kmax::Float64)
    tol = 1.0e-9 * kmax
    g = 0.0
    for kj in k
        a, b = minmax(g, abs(kj - first(k)))
        while a > tol
            a, b = abs(b - a * round(b / a)), a
            a, b = minmax(a, b)
        end
        g = b
    end
    g <= tol && return 0.0
    g < 1.0e-6 * kmax && return Inf
    return 2π / g
end

function check_dimension(::OpticalLattice, dim::Int)
    dim == 2 || throw(ArgumentError("OpticalLattice is two-dimensional, got dim = $dim"))
    return nothing
end

# (S, C)/n with Σⱼ exp(i kⱼ·x) = C + iS; S vanishes for a paired lattice.
function lattice_amplitudes(V::OpticalLattice, x::AbstractVector{Float64})
    s, c = 0.0, 0.0
    x1, x2 = x[1], x[2]
    if V.paired
        @inbounds for j in eachindex(V.kx) # bounds: the constructor gives kx and ky equal axes
            c += cos(V.kx[j] * x1 + V.ky[j] * x2)
        end
        return 0.0, 2c / V.nbeams
    end
    @inbounds for j in eachindex(V.kx) # bounds: the constructor gives kx and ky equal axes
        sφ, cφ = sincos(V.kx[j] * x1 + V.ky[j] * x2)
        s += sφ
        c += cφ
    end
    return s / V.nbeams, c / V.nbeams
end

function potential(V::OpticalLattice, x::AbstractVector{Float64})
    s, c = lattice_amplitudes(V, x)
    return V.depth * (s * s + c * c)
end

function virial(V::OpticalLattice, x::AbstractVector{Float64})
    s, c = lattice_amplitudes(V, x)
    # x·∇I = 2s (x·∇s) + 2c (x·∇c) with x·∇s = Σ cos φⱼ (kⱼ·x)/n and x·∇c = -Σ sin φⱼ (kⱼ·x)/n
    xds, xdc = 0.0, 0.0
    x1, x2 = x[1], x[2]
    if V.paired
        # the beams at k and -k contribute equally to x·∇c, and s = 0
        @inbounds for j in eachindex(V.kx) # bounds: the constructor gives kx and ky equal axes
            φ = V.kx[j] * x1 + V.ky[j] * x2
            xdc -= 2 * sin(φ) * φ
        end
    else
        @inbounds for j in eachindex(V.kx) # bounds: the constructor gives kx and ky equal axes
            φ = V.kx[j] * x1 + V.ky[j] * x2
            sφ, cφ = sincos(φ)
            xds += cφ * φ
            xdc -= sφ * φ
        end
    end
    return V.depth * 2 * (s * xds + c * xdc) / V.nbeams
end
