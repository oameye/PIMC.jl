"""
    AbstractInteraction

Pair interaction entering the pair-product action. For two particles whose relative
minimum-image displacement is `r` on slice j and `r′` on slice j+1, a subtype implements

- `pair_action(U, rr, rr′, dd, τ, λ) -> Float64`: ln[ρ(r, r′; τ)/ρ₀(r, r′; τ)], the logarithm
  of the relative pair propagator over its free counterpart, with `rr = |r|²`, `rr′ = |r′|²`
  and `dd = |r - r′|²`; `-Inf` where the propagator vanishes;
- `pair_action_derivative(U, rr, rr′, dd, τ, λ) -> Float64`: its derivative with respect to τ,
  used by the thermodynamic [`ThermodynamicEnergy`](@ref) estimator;
- `hardcore_radius(U) -> Float64`: separation below which the pair action is `-Inf`;
- optionally `interaction_range(U) -> Float64`: a separation R such that the pair action and
  its derivative are exactly zero whenever |r| > R or |r′| > R, unless the other end lies
  inside the hard core, where the action stays `-Inf` (default `Inf`). A finite range lets the
  moves skip particle pairs whose worldlines are provably farther apart;
- optionally `pair_virial(U, rr)` together with `supports_virial(U) = true`, which enables
  [`VirialEnergy`](@ref);
- optionally `exact_pair_propagator(U) = true` when `pair_action` is that of the exact
  two-body propagator over one time step, which enables the [`TakahashiImada`](@ref) action;
- optionally `prepare_interaction(U, dim, τ, λ)`, which validates `U` for a system and
  returns the interaction the sampler evaluates; an interaction that depends on the time
  step (such as a tabulated propagator) is built here from the system's own τ and λ.

The interface takes squared lengths, so isotropic interactions are dimension-generic and
evaluation never allocates.
"""
abstract type AbstractInteraction end

"""
    pair_action(U::AbstractInteraction, rr, rr′, dd, τ, λ) -> Float64

ln[ρ(r, r′; τ)/ρ₀(r, r′; τ)] for one pair link with |r|² = `rr`, |r′|² = `rr′` and
|r - r′|² = `dd`. Required for every [`AbstractInteraction`](@ref).
"""
function pair_action end

"""
    pair_action_derivative(U::AbstractInteraction, rr, rr′, dd, τ, λ) -> Float64

∂τ of [`pair_action`](@ref), used by the thermodynamic [`ThermodynamicEnergy`](@ref) estimator.
Required for every [`AbstractInteraction`](@ref).
"""
function pair_action_derivative end

"""
    pair_virial(U::AbstractInteraction, rr) -> Float64

U(r) + r·∇U(r)/2 at |r|² = `rr` for a pair potential U. Implemented together with
`supports_virial(U) = true`.
"""
function pair_virial end

"""Whether particles interact at all; only [`NoInteraction`](@ref) returns `false`."""
interacting(::AbstractInteraction) = true

"""
    hardcore_radius(U::AbstractInteraction) -> Float64

Separation below which the pair action is `-Inf`; initial configurations avoid it. Default 0.
"""
hardcore_radius(::AbstractInteraction) = 0.0

"""
    interaction_range(U::AbstractInteraction) -> Float64

A separation R such that the pair action and its derivative are exactly zero for a link
with |r| > R or |r′| > R, so the moves may skip particle pairs whose worldlines are farther
apart. Either end suffices because the bounds cover the beads of a worldline but not the bead
its last link reaches on the next particle of the permutation. The one exception is a link
with its other end inside the hard core, whose action stays `-Inf`: a move must see every
overlap, and an overlapping pair of beads always starts a link that pruning does not skip.
A primitive pair potential of finite range does not satisfy the contract (its link action
is nonzero while one end is in range) and keeps the default `Inf`, which disables pruning.
"""
interaction_range(::AbstractInteraction) = Inf

"""
    supports_virial(U::AbstractInteraction) -> Bool

Whether `U` implements [`pair_virial`](@ref), as required by [`VirialEnergy`](@ref).
Default `false`.
"""
supports_virial(::AbstractInteraction) = false

"""
    exact_pair_propagator(U::AbstractInteraction) -> Bool

Whether [`pair_action`](@ref PIMC.pair_action) of `U` is the logarithm of the exact relative
propagator of two particles over one time step, so that the pair-product weight is exact for
the kinetic and the pair term of two particles. Then the pair term needs no correction under
the [`TakahashiImada`](@ref) action, which a [`System`](@ref) accepts only for such an
interaction. A pair potential in the primitive approximation, with the link action
-τ/2 (U(r) + U(r′)), is not one: its correction would be the squared total force on every
particle. Default `false`.
"""
exact_pair_propagator(::AbstractInteraction) = false

"""
    prepare_interaction(U::AbstractInteraction, dim, τ, λ) -> AbstractInteraction

The interaction a [`System`](@ref) of dimension `dim`, time step `τ` and kinetic scale `λ`
evaluates for `U`, or an `ArgumentError` if `U` cannot describe that system. Called once by
the `System` constructor. The default returns `U`; an interaction specified independently of
the time step returns its prepared form, which `System` stores. Preparing once and passing the
result to several systems shares one immutable setup product between chains.
"""
prepare_interaction(U::AbstractInteraction, ::Int, ::Float64, ::Float64) = U

"""Non-interacting particles."""
struct NoInteraction <: AbstractInteraction end

interacting(::NoInteraction) = false
pair_action(::NoInteraction, rr, rr′, dd, τ, λ) = 0.0
pair_action_derivative(::NoInteraction, rr, rr′, dd, τ, λ) = 0.0
supports_virial(::NoInteraction) = true
exact_pair_propagator(::NoInteraction) = true
pair_virial(::NoInteraction, rr) = 0.0

"""
    HarmonicPair(κ)

Pair potential U(r) = κ r²/2 in the primitive approximation, -τ/2 (U(r) + U(r′)) per link.
The action is Gaussian, so the trapped two-body problem has exact finite-M results.
"""
struct HarmonicPair <: AbstractInteraction
    κ::Float64
    HarmonicPair(κ::Real) = isfinite(κ) ? new(Float64(κ)) : throw(ArgumentError("κ must be finite"))
end

pair_action(U::HarmonicPair, rr, rr′, dd, τ, λ) = -τ / 2 * (U.κ / 2) * (rr + rr′)
pair_action_derivative(U::HarmonicPair, rr, rr′, dd, τ, λ) = -(U.κ / 2) * (rr + rr′) / 2
supports_virial(::HarmonicPair) = true
pair_virial(U::HarmonicPair, rr) = U.κ * rr   # κr²/2 + r·(κr)/2

"""
    ContactInteraction2D(g0; rmax, ngrid = 200, rtol = 1e-8)

Two-dimensional s-wave contact interaction with dimensionless coupling `g0` and scattering
length a = exp(-2π/g0), in the pair-product approximation (arXiv:2406.03959, Sec. 5.1.2,
after Gautier et al.). A [`System`](@ref) tabulates its pair propagator for its own time step
and kinetic scale ([`ContactPropagator2D`](@ref PIMC.ContactPropagator2D)): the scattering
correction T(r, r′; σ) and ∂T/∂σ, with σ = 2λτ, on an `ngrid × ngrid` grid over [a, rmax],
interpolated bilinearly. Beyond `rmax` the pair propagator is taken to be free, and below `a`
it vanishes (hard core); `rtol` is the relative tolerance of the quadrature.

The correction integrates over scattering states only, so the deep two-body bound state is
excluded (the upper branch). With a ≪ ℓ, the shortest of the thermal and confinement lengths,
this reproduces the exact two-body spectrum (tested against the trapped pair, a/ℓ ≤ 0.03).
For larger a the upper-branch propagator is not positive, which no path-integral weight can
represent: exchange in particular is then overestimated, and the hard core makes the model a
hard-disk gas of radius a rather than a zero-range one.
"""
struct ContactInteraction2D <: AbstractInteraction
    g0::Float64
    rmax::Float64
    ngrid::Int
    rtol::Float64
end

function ContactInteraction2D(g0::Real; rmax::Real, ngrid::Integer = 200, rtol::Real = 1.0e-8)
    0 < g0 < Inf || throw(ArgumentError("g0 must be positive and finite"))
    rtol > 0 || throw(ArgumentError("rtol must be positive"))
    rmax < Inf || throw(ArgumentError("rmax must be finite"))
    ngrid >= 2 || throw(ArgumentError("ngrid must be at least 2"))
    a = exp(-2π / g0)
    rmax > a || throw(ArgumentError("rmax must exceed the scattering length $a"))
    return ContactInteraction2D(Float64(g0), Float64(rmax), Int(ngrid), Float64(rtol))
end

"""
    ContactPropagator2D

The pair propagator of a [`ContactInteraction2D`](@ref) tabulated for one time step τ and
kinetic scale λ, built by [`prepare_interaction`](@ref PIMC.prepare_interaction). Prepare it
once to share the table between systems with the same τ and λ; preparing it again checks
that they match.
"""
struct ContactPropagator2D <: AbstractInteraction
    a::Float64
    τ::Float64
    λ::Float64
    Δr::Float64      # grid step; the grid starts at a
    a2::Float64      # a², hard-core test on squared distances
    rmax2::Float64   # squared outer edge of the table
    T::Matrix{Float64}
    dTdσ::Matrix{Float64}
    function ContactPropagator2D(a, τ, λ, Δr, a2, rmax2, T::Matrix{Float64}, dTdσ::Matrix{Float64})
        n = size(T, 1)
        n >= 2 && size(T) == (n, n) && size(dTdσ) == (n, n) ||
            throw(ArgumentError("the tables must be square, equal in size and at least 2 × 2"))
        return new(a, τ, λ, Δr, a2, rmax2, T, dTdσ)
    end
end

function prepare_interaction(U::ContactInteraction2D, dim::Int, τ::Float64, λ::Float64)
    dim == 2 || throw(ArgumentError("ContactInteraction2D needs dim = 2, got $dim"))
    0 < τ < Inf && 0 < λ < Inf || throw(ArgumentError("τ and λ must be positive and finite"))
    a = exp(-2π / U.g0)
    σ = 2λ * τ
    rs = range(a, U.rmax; length = U.ngrid)
    T = zeros(U.ngrid, U.ngrid)
    dTdσ = zeros(U.ngrid, U.ngrid)
    for i in 1:U.ngrid, j in i:U.ngrid
        T[i, j], dTdσ[i, j] = scattering_correction(U.g0, σ, rs[i], rs[j], U.rtol)
        T[j, i], dTdσ[j, i] = T[i, j], dTdσ[i, j]
    end
    rlast = a + (U.ngrid - 1) * step(rs)
    return ContactPropagator2D(a, τ, λ, step(rs), a^2, rlast^2, T, dTdσ)
end

# t(k) of the 2D T-matrix, 1/((2/π)(γ + ln(k a/2))), written with ln a = -2π/g0.
contact_t(k, g0) = 1 / ((2 / π) * (Base.MathConstants.eulergamma + log(k / 2)) - 4 / g0)

function scattering_correction(g0, σ, r1, r2, rtol)
    function integrand(k)
        t = contact_t(k, g0)
        j1, j2 = besselj0(k * r1), besselj0(k * r2)
        y1, y2 = bessely0(k * r1), bessely0(k * r2)
        w = t^2 / (1 + t^2)
        return k * exp(-σ * k^2) * (-w * j1 * j2 - t / (1 + t^2) * (j1 * y2 + j2 * y1) + w * y1 * y2) / (2π)
    end
    # The T-matrix changes fastest around its pole k* = 2 exp(2π/g0 - γ); split there.
    kstar = 2 * exp(2π / g0 - Base.MathConstants.eulergamma)
    split = isfinite(kstar) && kstar < 1.0e6
    # T is compared with ρ₀ ~ 1/(4πσ); an absolute tolerance on that scale keeps the
    # far-separated entries, where T is ~1e-17, from exhausting the evaluation budget.
    atol = rtol * 1.0e-4 / (4π * σ)
    T = integrate(integrand, split, kstar, rtol, atol)
    dT = integrate(k -> -k^2 * integrand(k), split, kstar, rtol, atol / σ)
    return T, dT
end

function integrate(f, split::Bool, kstar::Float64, rtol, atol)
    split && return quadgk(f, 0.0, kstar, Inf; rtol, atol)[1]
    return quadgk(f, 0.0, Inf; rtol, atol)[1]
end

function prepare_interaction(U::ContactPropagator2D, dim::Int, τ::Float64, λ::Float64)
    dim == 2 || throw(ArgumentError("ContactPropagator2D needs dim = 2, got $dim"))
    isapprox(τ, U.τ; rtol = 1.0e-12) && isapprox(λ, U.λ; rtol = 1.0e-12) || throw(
        ArgumentError("ContactPropagator2D was tabulated for τ = $(U.τ), λ = $(U.λ); the system has τ = $τ, λ = $λ"),
    )
    return U
end

hardcore_radius(U::ContactPropagator2D) = U.a
exact_pair_propagator(::ContactInteraction2D) = true
exact_pair_propagator(::ContactPropagator2D) = true
interaction_range(U::ContactPropagator2D) = sqrt(U.rmax2)

# Bilinear interpolation on the uniform table; callers guarantee a ≤ r1, r2 ≤ rmax.
function interpolate_table(U::ContactPropagator2D, table::Matrix{Float64}, r1::Float64, r2::Float64)
    ngrid = size(table, 1)
    x = (r1 - U.a) / U.Δr + 1
    y = (r2 - U.a) / U.Δr + 1
    i = clamp(floor(Int, x), 1, ngrid - 1)
    j = clamp(floor(Int, y), 1, ngrid - 1)
    fx, fy = x - i, y - j
    # bounds: i, j ∈ 1:ngrid-1 by the clamp, and the constructor makes both tables ngrid × ngrid
    @inbounds return (1 - fx) * (1 - fy) * table[i, j] + fx * (1 - fy) * table[i + 1, j] +
        (1 - fx) * fy * table[i, j + 1] + fx * fy * table[i + 1, j + 1]
end

# Both tests run on squared distances. The hard core comes first: a bead inside the core of
# another must make every link it ends or starts impossible, whatever the other end.
function pair_action(U::ContactPropagator2D, rr, rr′, dd, τ, λ)
    (rr < U.a2 || rr′ < U.a2) && return -Inf
    (rr > U.rmax2 || rr′ > U.rmax2) && return 0.0
    r, r′ = sqrt(rr), sqrt(rr′)
    σ = 2λ * τ
    # T/ρ₀ with ρ₀ = exp(-dd/4σ)/(4πσ)
    ratio = interpolate_table(U, U.T, r, r′) * 4π * σ * exp(dd / (4σ))
    return ratio > -1 ? log1p(ratio) : -Inf
end

function pair_action_derivative(U::ContactPropagator2D, rr, rr′, dd, τ, λ)
    (rr < U.a2 || rr′ < U.a2) && return 0.0
    (rr > U.rmax2 || rr′ > U.rmax2) && return 0.0
    r, r′ = sqrt(rr), sqrt(rr′)
    σ = 2λ * τ
    q = 4π * σ * exp(dd / (4σ))                         # 1/ρ₀
    T = interpolate_table(U, U.T, r, r′)
    dT = interpolate_table(U, U.dTdσ, r, r′)
    dratio = dT * q + T * q * (1 / σ - dd / (4σ^2))     # ∂(T/ρ₀)/∂σ
    return 2λ * dratio / (1 + T * q)                     # ∂σ/∂τ = 2λ
end
