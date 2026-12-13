"""
    AbstractPotential

External one-body potential. A subtype implements

- `potential(V, x::AbstractVector{Float64}) -> Float64`, the value V(x);
- `virial(V, x::AbstractVector{Float64}) -> Float64`, x·∇V(x), used by [`VirialEnergy`](@ref);
- optionally `potential_and_gradient!(g, V, x::AbstractVector{Float64}) -> Float64`, which
  writes ∇V(x) to `g` and returns V(x) from one evaluation, together with
  `has_gradient(V) = true`, which enables the [`TakahashiImada`](@ref) action;
- optionally `hessian!(H, V, x::AbstractVector{Float64}) -> H`, which writes the Hessian of V
  at x to `H`, together with `has_hessian(V) = true`, which enables
  [`VirialEnergy`](@ref) under the [`TakahashiImada`](@ref) action;
- optionally `is_confining(V) = true` for a potential that confines the particles, which enables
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
    potential_and_gradient!(g::AbstractVector{Float64}, V::AbstractPotential, x::AbstractVector{Float64}) -> Float64

Write the gradient ∇V(x) at one bead to `g`, which has the length of `x`, and return the
value V(x), equal to [`potential`](@ref PIMC.potential)`(V, x)` bit for bit. The two share
their work (for [`OpticalLattice`](@ref) the phases of the beams), so a bead under the
[`TakahashiImada`](@ref) action costs one evaluation. That action and its estimators call
it; a potential used only with the [`Primitive`](@ref) action need not implement it. A
potential that implements it declares [`has_gradient`](@ref PIMC.has_gradient).
"""
function potential_and_gradient! end

"""
    hessian!(H::AbstractMatrix{Float64}, V::AbstractPotential, x::AbstractVector{Float64}) -> H

Write the Hessian ∂²V/∂xₐ∂x_b at one bead to `H`, a square matrix of the length of `x`, and
return `H`. Used by [`VirialEnergy`](@ref) under the [`TakahashiImada`](@ref) action; other
uses need not implement it. A potential that implements it declares
[`has_hessian`](@ref PIMC.has_hessian).
"""
function hessian! end

"""
    has_gradient(V::AbstractPotential) -> Bool

Whether `V` implements [`potential_and_gradient!`](@ref PIMC.potential_and_gradient!). A
[`System`](@ref) with the [`TakahashiImada`](@ref) action throws an `ArgumentError` at
construction for a potential without it. Default `false`.
"""
has_gradient(::AbstractPotential) = false

"""
    has_hessian(V::AbstractPotential) -> Bool

Whether `V` implements [`hessian!`](@ref PIMC.hessian!). [`VirialEnergy`](@ref) under the
[`TakahashiImada`](@ref) action throws an `ArgumentError` at construction for a potential
without it. Default `false`.
"""
has_hessian(::AbstractPotential) = false

"""
    is_confining(V::AbstractPotential) -> Bool

Whether `V` confines the particles, so that the virial theorem behind
[`VirialEnergy`](@ref) holds. [`worm_moves`](@ref) then opens worms of at most half the
worldline, because a worm short of most of its worldline would spread beyond the thermal
cloud. Default `false`.
"""
is_confining(::AbstractPotential) = false

"""
    is_rotation_invariant(V::AbstractPotential) -> Bool

Whether `V` is invariant under every rotation of the first two coordinates about the origin.
[`RotationalSuperfluidFraction`](@ref) requires this symmetry. Default `false`.
"""
is_rotation_invariant(::AbstractPotential) = false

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
is_rotation_invariant(::NoPotential) = true
potential_and_gradient!(g::AbstractVector{Float64}, ::NoPotential, x::AbstractVector{Float64}) = (fill!(g, 0.0); 0.0)
hessian!(H::AbstractMatrix{Float64}, ::NoPotential, x::AbstractVector{Float64}) = fill!(H, 0.0)
has_gradient(::NoPotential) = true
has_hessian(::NoPotential) = true

"""
    HarmonicTrap(k)

Isotropic trap V(x) = k|x|²/2. With λ = ħ²/2m = 1/2 the trap frequency is √k.
"""
struct HarmonicTrap <: AbstractPotential
    k::Float64
    HarmonicTrap(k::Real) = isfinite(k) ? new(Float64(k)) : throw(ArgumentError("k must be finite"))
end

is_confining(V::HarmonicTrap) = V.k > 0
is_rotation_invariant(::HarmonicTrap) = true
# ⟨x²⟩ = (ħ/2mω) coth(βħω/2) with ħω = √(2λk) and ħ/mω = √(2λ/k)
cloud_size(V::HarmonicTrap, λ::Float64, β::Float64) =
    V.k > 0 && λ > 0 && β > 0 ? sqrt(sqrt(2λ / V.k) / (2 * tanh(β * sqrt(2λ * V.k) / 2))) : Inf
potential(V::HarmonicTrap, x::AbstractVector{Float64}) = 0.5 * V.k * sum_abs2(x)
virial(V::HarmonicTrap, x::AbstractVector{Float64}) = V.k * sum_abs2(x)

has_gradient(::HarmonicTrap) = true
has_hessian(::HarmonicTrap) = true

function potential_and_gradient!(g::AbstractVector{Float64}, V::HarmonicTrap, x::AbstractVector{Float64})
    for d in eachindex(g, x)
        g[d] = V.k * x[d]
    end
    return potential(V, x)
end

function hessian!(H::AbstractMatrix{Float64}, V::HarmonicTrap, x::AbstractVector{Float64})
    axes(H) == (eachindex(x), eachindex(x)) || throw(DimensionMismatch("H must be square with the axes of x"))
    for b in eachindex(x), a in eachindex(x)
        H[a, b] = a == b ? V.k : 0.0
    end
    return H
end

"""
    lattice_angles(n) -> Vector{Float64}

Beam angles of the Integer Lattice Method (arXiv:2406.03959, Ch. 3) for field norm `n`: one
beam for every Gaussian integer p + iq with p² + q² = n, at the angle whose wave vector
points along (p, q). `n = 1` is the square lattice of four beams; `n = 25` and `n = 65`
give the ring lattices of twelve and sixteen beams. Throws an `ArgumentError` when `n` is
not a sum of two squares. Pass the result to [`OpticalLattice`](@ref).
"""
function lattice_angles(n::Integer)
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
[`lattice_angles`](@ref) gives the beam angles of the lattices of the Integer Lattice Method.

    OpticalLattice(depth, kx, ky)

The same pattern from the wave vectors (kx[j], ky[j]) of the beams; the vectors are copied.

`V` repeats along a box axis only when the components of the wave-vector differences along it
are commensurate; [`periods`](@ref PIMC.periods) reports the periods, √n along both axes for
`lattice_angles(n)` at `scale = 1` (5 for n = 25, √65 for n = 65). A beam set without a
period along an axis, such as five beams at 72°, fits no periodic box.

When every beam has a partner whose wave vector is its negative to within rounding (eight
units in the last place of |k|), the partner is taken as exactly opposite and the pattern is
evaluated as (2 Σ cos(kⱼ·x))² over one beam of each pair, which is what
[`is_inversion_symmetric`](@ref PIMC.is_inversion_symmetric) reports. Every lattice of
[`lattice_angles`](@ref) is of this kind. Any other beam set is summed in full.
"""
struct OpticalLattice{V <: AbstractVector{Float64}} <: AbstractPotential
    depth::Float64
    kx::V    # the beams that are summed: all of them, or one of each ±k pair
    ky::V
    nbeams::Int
    paired::Bool           # every beam has a partner at -k, and kx, ky hold one of each pair
    function OpticalLattice(depth::Float64, kx::V, ky::V, nbeams::Int, paired::Bool) where {V <: AbstractVector{Float64}}
        return new{V}(depth, kx, ky, nbeams, paired)
    end
    function OpticalLattice(depth::Float64, kx::Vector{Float64}, ky::Vector{Float64})
        axes(kx) == axes(ky) || throw(ArgumentError("kx and ky need one entry per beam"))
        half = inversion_half(kx, ky)
        isempty(half) && return new{Vector{Float64}}(depth, copy(kx), copy(ky), length(kx), false)
        return new{Vector{Float64}}(depth, kx[half], ky[half], length(kx), true)
    end
end

"""
    is_inversion_symmetric(V::OpticalLattice) -> Bool

Whether every beam of `V` has a partner at the opposite wave vector, so that `V` is
evaluated over one beam of each pair (see [`OpticalLattice`](@ref)).
"""
is_inversion_symmetric(V::OpticalLattice) = V.paired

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

has_gradient(::OpticalLattice) = true
has_hessian(::OpticalLattice) = true

# One pass over the beams for V and ∇V. With I = s² + c² the intensity, ∇I = 2s ∇s + 2c ∇c with
# ∇s = Σ cos φⱼ kⱼ/n and ∇c = -Σ sin φⱼ kⱼ/n. The amplitudes are summed in the order of
# `lattice_amplitudes` and sincos equals sin and cos bit for bit, so V is that of `potential`.
function potential_and_gradient!(g::AbstractVector{Float64}, V::OpticalLattice, x::AbstractVector{Float64})
    checkbounds(g, 2)
    s, c, ds1, ds2, dc1, dc2 = 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
    x1, x2 = x[1], x[2]
    if V.paired
        # the beams at k and -k contribute equally to c and ∇c, and s = 0
        @inbounds for j in eachindex(V.kx) # bounds: the constructor gives kx and ky equal axes
            sφ, cφ = sincos(V.kx[j] * x1 + V.ky[j] * x2)
            c += cφ
            t = 2 * sφ
            dc1 -= t * V.kx[j]
            dc2 -= t * V.ky[j]
        end
        c = 2c / V.nbeams
    else
        @inbounds for j in eachindex(V.kx) # bounds: the constructor gives kx and ky equal axes
            sφ, cφ = sincos(V.kx[j] * x1 + V.ky[j] * x2)
            s += sφ
            c += cφ
            ds1 += cφ * V.kx[j]
            ds2 += cφ * V.ky[j]
            dc1 -= sφ * V.kx[j]
            dc2 -= sφ * V.ky[j]
        end
        s, c = s / V.nbeams, c / V.nbeams
    end
    g[1] = V.depth * 2 * (s * ds1 + c * dc1) / V.nbeams
    g[2] = V.depth * 2 * (s * ds2 + c * dc2) / V.nbeams
    return V.depth * (s * s + c * c)
end

# ∂ₐ∂_b I = 2(∂ₐs ∂_b s + ∂ₐc ∂_b c + s ∂ₐ∂_b s + c ∂ₐ∂_b c) with ∂ₐ∂_b s = -Σ sin φⱼ kₐkᵦ/n and
# ∂ₐ∂_b c = -Σ cos φⱼ kₐkᵦ/n. For a paired lattice the sine sums vanish and the cosine sums
# double over one beam of each pair.
function hessian!(H::AbstractMatrix{Float64}, V::OpticalLattice, x::AbstractVector{Float64})
    axes(H) == (1:2, 1:2) || throw(DimensionMismatch("H must be 2 × 2"))
    w = V.paired ? 2.0 : 1.0
    s, c, ds1, ds2, dc1, dc2 = 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
    s11, s12, s22, c11, c12, c22 = 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
    x1, x2 = x[1], x[2]
    @inbounds for j in eachindex(V.kx) # bounds: the constructor gives kx and ky equal axes
        k1, k2 = V.kx[j], V.ky[j]
        sφ, cφ = sincos(k1 * x1 + k2 * x2)
        if !V.paired
            s += sφ
            ds1 += cφ * k1
            ds2 += cφ * k2
            s11 -= sφ * k1 * k1
            s12 -= sφ * k1 * k2
            s22 -= sφ * k2 * k2
        end
        c += w * cφ
        dc1 -= w * sφ * k1
        dc2 -= w * sφ * k2
        c11 -= w * cφ * k1 * k1
        c12 -= w * cφ * k1 * k2
        c22 -= w * cφ * k2 * k2
    end
    f = V.depth * 2 / V.nbeams^2
    H[1, 1] = f * (ds1 * ds1 + dc1 * dc1 + s * s11 + c * c11)
    H[1, 2] = H[2, 1] = f * (ds1 * ds2 + dc1 * dc2 + s * s12 + c * c12)
    H[2, 2] = f * (ds2 * ds2 + dc2 * dc2 + s * s22 + c * c22)
    return H
end
