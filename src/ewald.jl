# Long-range 3D Ewald interactions for Coulomb and aligned dipolar bosons in a periodic cubic
# box (ADR 0115; docs/derivations.md §30).

const INV_SQRT_PI = 1.0 / sqrt(π)
const EWALD_DEFAULT_ALPHA_L = 2.5

# Canonicalize (dx, dy, dz) to the lexicographically non-negative half-space so that
# inversion-symmetric pair sums V(r) = V(-r) are bit-identical when particles p and q are
# swapped (required by the bit-identical pair-cache invariant in `check_invariants`).
@inline function canonical_halfspace(dx::Float64, dy::Float64, dz::Float64)
    if dx < 0.0 || (dx == 0.0 && (dy < 0.0 || (dy == 0.0 && dz < 0.0)))
        return -dx + 0.0, -dy + 0.0, -dz + 0.0, -1.0
    end
    return dx + 0.0, dy + 0.0, dz + 0.0, 1.0
end

# (exp(-z²), √π erfcx(z)) for z ≥ 0 using the pure-Base Chebyshev/asymptotic representation
# from `interactions.jl` (trim-safe, GPU-compatible, accurate to 1.1·10⁻¹⁵ relative).
@inline function ewald_exp_erfcx(z::Float64)
    e = exp(-z * z)
    q = z < SERIES_ONSET ? scaled_erfcx(z) : reflection_terms(z)[1]
    return e, q
end

# ---------------------------------------------------------------------------------------------
# 3D Coulomb Ewald interaction (neutralizing uniform background)

"""
    EwaldCoulombInteraction(g; α = 0.0, tol = 1e-12)

Three-dimensional Coulomb pair interaction `v(r) = g / r` (`g > 0`) with a uniform neutralizing
background in a periodic cubic box of side `L`, evaluated by Ewald summation
(`docs/derivations.md` §30):

    V(r) = g [ Σₙ erfc(α |r + nL|) / |r + nL|
             + (4π / L³) Σ_{k≠0} (e^{-k²/(4α²)} / k²) cos(k·r)
             - π / (α² L³) ],

together with the constant per-particle Madelung self-energy
`v_self = (g / 2) ξ_SC / L` (`ξ_SC ≈ -2.83729747948062`), which enters every bead potential
so that the total N-particle potential energy is `Σ_{p<q} V(r_p - r_q) + N v_self` in both
the [`Canonical`](@ref) and [`GrandCanonical`](@ref) ensembles.

`prepare_interaction` builds the prepared [`EwaldCoulomb`](@ref PathIntegralMonteCarlo.EwaldCoulomb) table for
a system's box side `L` (and requires `dim = 3`). Setting `α = 0` (the default) chooses the
balanced splitting `α = 2.5 / L`; a positive finite `α` fixes the splitting explicitly. `tol`
sets the truncation target for both real- and reciprocal-space sums (default `1e-12`).
"""
struct EwaldCoulombInteraction <: AbstractInteraction
    g::Float64
    α::Float64
    tol::Float64
    function EwaldCoulombInteraction(g::Real; α::Real = 0.0, tol::Real = 1.0e-12)
        0 < g < Inf || throw(ArgumentError("g must be positive and finite, got $g"))
        0 <= α < Inf || throw(ArgumentError("α must be non-negative and finite, got $α"))
        0 < tol < 1 || throw(ArgumentError("tol must lie in (0, 1), got $tol"))
        return new(Float64(g), Float64(α), Float64(tol))
    end
end

"""
    EwaldCoulomb

Prepared three-dimensional Coulomb Ewald interaction for one cubic box of side `L`, built by
[`prepare_interaction`](@ref PathIntegralMonteCarlo.prepare_interaction) from [`EwaldCoulombInteraction`](@ref).
Independent of the time step `τ` and kinetic scale `λ`, so one prepared table can be shared
across temperatures in [`Tempering`](@ref) and [`Replicas`](@ref).
"""
struct EwaldCoulomb{V <: AbstractVector{Float64}} <: AbstractInteraction
    g::Float64
    L::Float64
    α::Float64
    rcut2::Float64
    nmax::Int
    bg::Float64
    v_self::Float64
    kx::V
    ky::V
    kz::V
    wk::V
end

function prepare_interaction(::EwaldCoulombInteraction, ::Int, ::Float64, ::Float64)
    throw(ArgumentError("EwaldCoulombInteraction requires the box side L: call prepare_interaction(U, dim, τ, λ, L)"))
end

function prepare_interaction(U::EwaldCoulombInteraction, dim::Int, τ::Float64, λ::Float64, L::Float64)
    dim == 3 || throw(ArgumentError("EwaldCoulombInteraction needs dim = 3, got $dim"))
    0 < τ < Inf && 0 < λ < Inf || throw(ArgumentError("τ and λ must be positive and finite"))
    0 < L < Inf || throw(ArgumentError("the box side L must be positive and finite, got $L"))
    α = U.α > 0.0 ? U.α : EWALD_DEFAULT_ALPHA_L / L
    s = sqrt(-log(U.tol)) + 0.5
    rcut = s / α
    rcut2 = rcut * rcut
    nmax = ceil(Int, rcut / L + 0.5)
    kcut = 2.0 * α * s
    kcut2 = kcut * kcut
    k0 = 2π / L
    mmax = ceil(Int, kcut / k0)
    inv_4α2 = 1.0 / (4.0 * α * α)
    pref = 2.0 * U.g * (4π / (L * L * L))

    kx = Float64[]
    ky = Float64[]
    kz = Float64[]
    wk = Float64[]
    recip_sum_0 = 0.0
    for mx in 0:mmax
        my_lo = mx == 0 ? 0 : -mmax
        for my in my_lo:mmax
            mz_lo = (mx == 0 && my == 0) ? 1 : -mmax
            for mz in mz_lo:mmax
                kxv = k0 * mx
                kyv = k0 * my
                kzv = k0 * mz
                k2 = kxv * kxv + kyv * kyv + kzv * kzv
                k2 <= kcut2 || continue
                w = pref * exp(-k2 * inv_4α2) / k2
                push!(kx, kxv)
                push!(ky, kyv)
                push!(kz, kzv)
                push!(wk, w)
                recip_sum_0 += w
            end
        end
    end

    # Self-energy per particle: (g/2) * lim_{r→0} [V_Ewald(r)/g - 1/r] = (g/2) ξ_SC / L.
    real_sum_0 = 0.0
    for nx in (-nmax):nmax, ny in (-nmax):nmax, nz in (-nmax):nmax
        (nx == 0 && ny == 0 && nz == 0) && continue
        rx = nx * L
        ry = ny * L
        rz = nz * L
        R2 = rx * rx + ry * ry + rz * rz
        R2 <= rcut2 || continue
        R = sqrt(R2)
        e, q = ewald_exp_erfcx(α * R)
        real_sum_0 += INV_SQRT_PI * e * q / R
    end
    bg = -U.g * π / (α * α * L * L * L)
    v_self = 0.5 * (U.g * real_sum_0 + recip_sum_0 - 2.0 * U.g * α * INV_SQRT_PI + bg)
    return EwaldCoulomb(U.g, L, α, rcut2, nmax, bg, v_self, kx, ky, kz, wk)
end

function prepare_interaction(U::EwaldCoulomb, dim::Int, τ::Float64, λ::Float64)
    dim == 3 || throw(ArgumentError("EwaldCoulomb needs dim = 3, got $dim"))
    0 < τ < Inf && 0 < λ < Inf || throw(ArgumentError("τ and λ must be positive and finite"))
    return U
end

function prepare_interaction(U::EwaldCoulomb, dim::Int, τ::Float64, λ::Float64, L::Float64)
    dim == 3 || throw(ArgumentError("EwaldCoulomb needs dim = 3, got $dim"))
    0 < τ < Inf && 0 < λ < Inf || throw(ArgumentError("τ and λ must be positive and finite"))
    isapprox(L, U.L; rtol = 1.0e-12) || throw(
        ArgumentError("EwaldCoulomb was prepared for L = $(U.L); the system has L = $L"),
    )
    return U
end

has_bead_terms(::EwaldCoulomb) = true
is_anisotropic(::EwaldCoulomb) = true
has_vector_gradient(::EwaldCoulomb) = true
has_parameter_derivative(::EwaldCoulomb) = true
has_linear_parameter_derivative(::EwaldCoulomb) = true
@inline derivative_interaction(U::EwaldCoulomb) = (U, inv(U.g))
has_pair_action_mixed_derivative(::EwaldCoulomb) = true
has_centroid_virial_parameter_derivative(::EwaldCoulomb) = true
interaction_self_energy(U::EwaldCoulomb) = U.v_self
interaction_self_energy_parameter_derivative(U::EwaldCoulomb) = U.v_self / U.g

@inline function pair_value_and_gradient_vec_parameter_derivative(U::EwaldCoulomb, dx::Float64, dy::Float64, dz::Float64)
    v, gx, gy, gz = pair_value_and_gradient_vec(U, dx, dy, dz)
    invg = inv(U.g)
    return (v * invg, gx * invg, gy * invg, gz * invg)
end

@inline bead_pair_action(::EwaldCoulomb, g, g′, τ) = -τ / 2 * (g + g′)
@inline bead_pair_action_derivative(::EwaldCoulomb, g, g′, τ) = -(g + g′) / 2

function bead_term_vec(U::EwaldCoulomb, dx::Float64, dy::Float64, dz::Float64)
    (dx == 0.0 && dy == 0.0 && dz == 0.0) && return Inf
    dx, dy, dz, _ = canonical_halfspace(dx, dy, dz)
    L, α, rcut2, nmax = U.L, U.α, U.rcut2, U.nmax
    real_sum = 0.0
    for nx in (-nmax):nmax
        rx = dx + nx * L
        rx2 = rx * rx
        rx2 > rcut2 && continue
        for ny in (-nmax):nmax
            ry = dy + ny * L
            rxy2 = rx2 + ry * ry
            rxy2 > rcut2 && continue
            for nz in (-nmax):nmax
                rz = dz + nz * L
                R2 = rxy2 + rz * rz
                R2 <= rcut2 || continue
                R = sqrt(R2)
                e, q = ewald_exp_erfcx(α * R)
                real_sum += INV_SQRT_PI * e * q / R
            end
        end
    end
    recip_sum = 0.0
    kx, ky, kz, wk = U.kx, U.ky, U.kz, U.wk
    # bounds: kx, ky, kz, wk are constructed with identical length by prepare_interaction
    @inbounds for m in eachindex(wk, kx, ky, kz)
        recip_sum += wk[m] * cos(kx[m] * dx + ky[m] * dy + kz[m] * dz)
    end
    return U.g * real_sum + recip_sum + U.bg
end

function pair_value_and_gradient_vec(U::EwaldCoulomb, dx::Float64, dy::Float64, dz::Float64)
    (dx == 0.0 && dy == 0.0 && dz == 0.0) && return (Inf, 0.0, 0.0, 0.0)
    dx, dy, dz, sgn = canonical_halfspace(dx, dy, dz)
    L, α, rcut2, nmax = U.L, U.α, U.rcut2, U.nmax
    real_sum = 0.0
    gx_r, gy_r, gz_r = 0.0, 0.0, 0.0
    two_α = 2.0 * α
    for nx in (-nmax):nmax
        rx = dx + nx * L
        rx2 = rx * rx
        rx2 > rcut2 && continue
        for ny in (-nmax):nmax
            ry = dy + ny * L
            rxy2 = rx2 + ry * ry
            rxy2 > rcut2 && continue
            for nz in (-nmax):nmax
                rz = dz + nz * L
                R2 = rxy2 + rz * rz
                R2 <= rcut2 || continue
                R = sqrt(R2)
                invR = 1.0 / R
                invR2 = invR * invR
                e, q = ewald_exp_erfcx(α * R)
                c = INV_SQRT_PI * e
                real_sum += c * q * invR
                B = c * invR2 * (q * invR + two_α)
                gx_r -= B * rx
                gy_r -= B * ry
                gz_r -= B * rz
            end
        end
    end
    g = U.g
    val = g * real_sum + U.bg
    gx, gy, gz = g * gx_r, g * gy_r, g * gz_r
    kx, ky, kz, wk = U.kx, U.ky, U.kz, U.wk
    # bounds: kx, ky, kz, wk are constructed with identical length by prepare_interaction
    @inbounds for m in eachindex(wk, kx, ky, kz)
        kxm, kym, kzm, wm = kx[m], ky[m], kz[m], wk[m]
        s, c = sincos(kxm * dx + kym * dy + kzm * dz)
        val += wm * c
        ws = wm * s
        gx -= ws * kxm
        gy -= ws * kym
        gz -= ws * kzm
    end
    return (val, sgn * gx, sgn * gy, sgn * gz)
end

bead_term(::EwaldCoulomb, rr) =
    throw(ArgumentError("EwaldCoulomb is anisotropic in a periodic cubic box; use bead_term_vec(U, dx, dy, dz)"))
pair_action(::EwaldCoulomb, rr, rr′, dd, τ, λ) =
    throw(ArgumentError("EwaldCoulomb is anisotropic in a periodic cubic box; use bead_term_vec(U, dx, dy, dz)"))
pair_action_derivative(::EwaldCoulomb, rr, rr′, dd, τ, λ) =
    throw(ArgumentError("EwaldCoulomb is anisotropic in a periodic cubic box; use bead_term_vec(U, dx, dy, dz)"))

# ---------------------------------------------------------------------------------------------
# 3D Dipolar Ewald interaction (aligned dipoles, spherical-shell / vacuum boundary conditions)

"""
    EwaldDipolarInteraction(D; axis = (0.0, 0.0, 1.0), rcore = 0.0, α = 0.0, tol = 1e-12)

Three-dimensional aligned dipolar pair interaction

    v_dd(r) = D [1 - 3 (r̂ · n̂)²] / r³

(`D > 0`, polarization unit vector `n̂ = axis / |axis|`) in a periodic cubic box of side `L`,
evaluated by Ewald summation with spherical-shell (vacuum) boundary conditions
(`docs/derivations.md` §30):

    V(r) = D [ Σₙ (B(α, Rₙ) - (n̂ · Rₙ)² C(α, Rₙ))
             + (4π / L³) Σ_{k≠0} ((k · n̂)² / k²) e^{-k²/(4α²)} cos(k · r)
             + 4π / (3 L³) ],

where `Rₙ = r + nL`, `B(α, R) = erfc(αR)/R³ + (2α/√π) e^{-α²R²}/R²`, and
`C(α, R) = 3 erfc(αR)/R⁵ + (2α/√π)(2α² + 3/R²) e^{-α²R²}/R²`. With spherical-shell boundary
conditions the dipole tensor is exactly traceless (`V(r; x̂) + V(r; ŷ) + V(r; ẑ) = 0`), its
spatial average over the box vanishes, and the simple-cubic self-energy vanishes identically.

Because bare 3D dipoles are head-to-tail attractive (`-2D/r³ → -∞`), PIMC simulations require
a non-zero short-range hard-core radius `rcore > 0` (`V = +∞` for `|r| < rcore`) to prevent
collapse; `rcore = 0.0` (the default) evaluates the exact unregularized dipolar Ewald sum.
[`CentroidVirialEnergy`](@ref) requires `rcore == 0.0` because a hard core carries a boundary
impulse. `α = 0` selects the balanced splitting `α = 2.5 / L`; `tol` sets the truncation
target (default `1e-12`).
"""
struct EwaldDipolarInteraction <: AbstractInteraction
    D::Float64
    nx::Float64
    ny::Float64
    nz::Float64
    rcore::Float64
    α::Float64
    tol::Float64
    function EwaldDipolarInteraction(
            D::Real; axis = (0.0, 0.0, 1.0), rcore::Real = 0.0, α::Real = 0.0, tol::Real = 1.0e-12,
        )
        0 < D < Inf || throw(ArgumentError("D must be positive and finite, got $D"))
        length(axis) == 3 || throw(ArgumentError("axis must have length 3, got $(length(axis))"))
        ax, ay, az = Float64(axis[1]), Float64(axis[2]), Float64(axis[3])
        isfinite(ax) && isfinite(ay) && isfinite(az) || throw(ArgumentError("axis components must be finite"))
        nrm = sqrt(ax * ax + ay * ay + az * az)
        nrm > 0.0 || throw(ArgumentError("axis must be non-zero"))
        0 <= rcore < Inf || throw(ArgumentError("rcore must be non-negative and finite, got $rcore"))
        0 <= α < Inf || throw(ArgumentError("α must be non-negative and finite, got $α"))
        0 < tol < 1 || throw(ArgumentError("tol must lie in (0, 1), got $tol"))
        return new(Float64(D), ax / nrm, ay / nrm, az / nrm, Float64(rcore), Float64(α), Float64(tol))
    end
end

"""
    EwaldDipolar

Prepared three-dimensional aligned dipolar Ewald interaction for one cubic box of side `L`,
built by [`prepare_interaction`](@ref PathIntegralMonteCarlo.prepare_interaction) from
[`EwaldDipolarInteraction`](@ref). Independent of `τ` and `λ`.
"""
struct EwaldDipolar{V <: AbstractVector{Float64}} <: AbstractInteraction
    D::Float64
    nx::Float64
    ny::Float64
    nz::Float64
    rcore::Float64
    rcore2::Float64
    L::Float64
    α::Float64
    rcut2::Float64
    nmax::Int
    surface::Float64
    v_self::Float64
    kx::V
    ky::V
    kz::V
    wk::V
end

function prepare_interaction(::EwaldDipolarInteraction, ::Int, ::Float64, ::Float64)
    throw(ArgumentError("EwaldDipolarInteraction requires the box side L: call prepare_interaction(U, dim, τ, λ, L)"))
end

function prepare_interaction(U::EwaldDipolarInteraction, dim::Int, τ::Float64, λ::Float64, L::Float64)
    dim == 3 || throw(ArgumentError("EwaldDipolarInteraction needs dim = 3, got $dim"))
    0 < τ < Inf && 0 < λ < Inf || throw(ArgumentError("τ and λ must be positive and finite"))
    0 < L < Inf || throw(ArgumentError("the box side L must be positive and finite, got $L"))
    2.0 * U.rcore < L || throw(ArgumentError("rcore = $(U.rcore) must be below half the box side L/2 = $(L / 2)"))
    α = U.α > 0.0 ? U.α : EWALD_DEFAULT_ALPHA_L / L
    s = sqrt(-log(U.tol)) + 0.5
    rcut = s / α
    rcut2 = rcut * rcut
    nmax = ceil(Int, rcut / L + 0.5)
    kcut = 2.0 * α * s
    kcut2 = kcut * kcut
    k0 = 2π / L
    mmax = ceil(Int, kcut / k0)
    inv_4α2 = 1.0 / (4.0 * α * α)
    pref = 2.0 * U.D * (4π / (L * L * L))
    dnx, dny, dnz = U.nx, U.ny, U.nz

    kx = Float64[]
    ky = Float64[]
    kz = Float64[]
    wk = Float64[]
    recip_sum_0 = 0.0
    for mx in 0:mmax
        my_lo = mx == 0 ? 0 : -mmax
        for my in my_lo:mmax
            mz_lo = (mx == 0 && my == 0) ? 1 : -mmax
            for mz in mz_lo:mmax
                kxv = k0 * mx
                kyv = k0 * my
                kzv = k0 * mz
                k2 = kxv * kxv + kyv * kyv + kzv * kzv
                k2 <= kcut2 || continue
                kn = kxv * dnx + kyv * dny + kzv * dnz
                kn == 0.0 && continue
                w = pref * (kn * kn / k2) * exp(-k2 * inv_4α2)
                push!(kx, kxv)
                push!(ky, kyv)
                push!(kz, kzv)
                push!(wk, w)
                recip_sum_0 += w
            end
        end
    end

    # Self-energy per particle: (D/2) * lim_{r→0} [V_Ewald(r)/D - (1 - 3(r̂·n̂)²)/r³].
    # In a cubic box with spherical-shell boundary conditions this vanishes identically.
    real_sum_0 = 0.0
    two_α = 2.0 * α
    four_α3 = 4.0 * α * α * α
    for nx in (-nmax):nmax, ny in (-nmax):nmax, nz in (-nmax):nmax
        (nx == 0 && ny == 0 && nz == 0) && continue
        rx = nx * L
        ry = ny * L
        rz = nz * L
        R2 = rx * rx + ry * ry + rz * rz
        R2 <= rcut2 || continue
        R = sqrt(R2)
        invR = 1.0 / R
        invR2 = invR * invR
        e, q = ewald_exp_erfcx(α * R)
        c = INV_SQRT_PI * e * invR2
        B = c * (q * invR + two_α)
        C = c * (3.0 * q * invR * invR2 + 6.0 * α * invR2 + four_α3)
        rn = rx * dnx + ry * dny + rz * dnz
        real_sum_0 += B - rn * rn * C
    end
    surface = U.D * (4π / (3.0 * L * L * L))
    v_self = 0.5 * (U.D * real_sum_0 + recip_sum_0 - U.D * (4.0 * α * α * α / 3.0) * INV_SQRT_PI + surface)
    return EwaldDipolar(U.D, dnx, dny, dnz, U.rcore, U.rcore * U.rcore, L, α, rcut2, nmax, surface, v_self, kx, ky, kz, wk)
end

function prepare_interaction(U::EwaldDipolar, dim::Int, τ::Float64, λ::Float64)
    dim == 3 || throw(ArgumentError("EwaldDipolar needs dim = 3, got $dim"))
    0 < τ < Inf && 0 < λ < Inf || throw(ArgumentError("τ and λ must be positive and finite"))
    return U
end

function prepare_interaction(U::EwaldDipolar, dim::Int, τ::Float64, λ::Float64, L::Float64)
    dim == 3 || throw(ArgumentError("EwaldDipolar needs dim = 3, got $dim"))
    0 < τ < Inf && 0 < λ < Inf || throw(ArgumentError("τ and λ must be positive and finite"))
    isapprox(L, U.L; rtol = 1.0e-12) || throw(
        ArgumentError("EwaldDipolar was prepared for L = $(U.L); the system has L = $L"),
    )
    return U
end

has_bead_terms(::EwaldDipolar) = true
is_anisotropic(::EwaldDipolar) = true
has_vector_gradient(U::EwaldDipolar) = U.rcore == 0.0
has_parameter_derivative(::EwaldDipolar) = true
has_linear_parameter_derivative(::EwaldDipolar) = true
@inline derivative_interaction(U::EwaldDipolar) = (U, inv(U.D))
has_pair_action_mixed_derivative(::EwaldDipolar) = true
has_centroid_virial_parameter_derivative(U::EwaldDipolar) = U.rcore == 0.0
core_radius(U::EwaldDipolar) = U.rcore
interaction_self_energy(U::EwaldDipolar) = U.v_self
interaction_self_energy_parameter_derivative(U::EwaldDipolar) = U.v_self / U.D

@inline function pair_value_and_gradient_vec_parameter_derivative(U::EwaldDipolar, dx::Float64, dy::Float64, dz::Float64)
    v, gx, gy, gz = pair_value_and_gradient_vec(U, dx, dy, dz)
    invD = inv(U.D)
    return (v * invD, gx * invD, gy * invD, gz * invD)
end

@inline bead_pair_action(::EwaldDipolar, g, g′, τ) = -τ / 2 * (g + g′)
@inline bead_pair_action_derivative(::EwaldDipolar, g, g′, τ) = -(g + g′) / 2

function bead_term_vec(U::EwaldDipolar, dx::Float64, dy::Float64, dz::Float64)
    r2 = dx * dx + dy * dy + dz * dz
    (r2 == 0.0 || r2 < U.rcore2) && return Inf
    dx, dy, dz, _ = canonical_halfspace(dx, dy, dz)
    L, α, rcut2, nmax = U.L, U.α, U.rcut2, U.nmax
    dnx, dny, dnz = U.nx, U.ny, U.nz
    two_α = 2.0 * α
    four_α3 = 4.0 * α * α * α
    real_sum = 0.0
    for nx in (-nmax):nmax
        rx = dx + nx * L
        rx2 = rx * rx
        rx2 > rcut2 && continue
        for ny in (-nmax):nmax
            ry = dy + ny * L
            rxy2 = rx2 + ry * ry
            rxy2 > rcut2 && continue
            for nz in (-nmax):nmax
                rz = dz + nz * L
                R2 = rxy2 + rz * rz
                R2 <= rcut2 || continue
                R = sqrt(R2)
                invR = 1.0 / R
                invR2 = invR * invR
                e, q = ewald_exp_erfcx(α * R)
                c = INV_SQRT_PI * e * invR2
                B = c * (q * invR + two_α)
                C = c * (3.0 * q * invR * invR2 + 6.0 * α * invR2 + four_α3)
                rn = rx * dnx + ry * dny + rz * dnz
                real_sum += B - rn * rn * C
            end
        end
    end
    recip_sum = 0.0
    kx, ky, kz, wk = U.kx, U.ky, U.kz, U.wk
    # bounds: kx, ky, kz, wk are constructed with identical length by prepare_interaction
    @inbounds for m in eachindex(wk, kx, ky, kz)
        recip_sum += wk[m] * cos(kx[m] * dx + ky[m] * dy + kz[m] * dz)
    end
    return U.D * real_sum + recip_sum + U.surface
end

function pair_value_and_gradient_vec(U::EwaldDipolar, dx::Float64, dy::Float64, dz::Float64)
    r2 = dx * dx + dy * dy + dz * dz
    (r2 == 0.0 || r2 < U.rcore2) && return (Inf, 0.0, 0.0, 0.0)
    dx, dy, dz, sgn = canonical_halfspace(dx, dy, dz)
    L, α, rcut2, nmax = U.L, U.α, U.rcut2, U.nmax
    dnx, dny, dnz = U.nx, U.ny, U.nz
    α2 = α * α
    two_α = 2.0 * α
    four_α3 = 4.0 * α * α2
    eight_α5 = 8.0 * α * α2 * α2
    twenty_α3 = 20.0 * α * α2
    real_sum = 0.0
    gx_r, gy_r, gz_r = 0.0, 0.0, 0.0
    for nx in (-nmax):nmax
        rx = dx + nx * L
        rx2 = rx * rx
        rx2 > rcut2 && continue
        for ny in (-nmax):nmax
            ry = dy + ny * L
            rxy2 = rx2 + ry * ry
            rxy2 > rcut2 && continue
            for nz in (-nmax):nmax
                rz = dz + nz * L
                R2 = rxy2 + rz * rz
                R2 <= rcut2 || continue
                R = sqrt(R2)
                invR = 1.0 / R
                invR2 = invR * invR
                invR3 = invR * invR2
                invR4 = invR2 * invR2
                e, q = ewald_exp_erfcx(α * R)
                c = INV_SQRT_PI * e * invR2
                B = c * (q * invR + two_α)
                C = c * (3.0 * q * invR3 + 6.0 * α * invR2 + four_α3)
                Dew = c * (15.0 * q * invR3 * invR2 + 30.0 * α * invR4 + twenty_α3 * invR2 + eight_α5)
                rn = rx * dnx + ry * dny + rz * dnz
                rn2 = rn * rn
                real_sum += B - rn2 * C
                # ∇[B - (n̂·R)² C] = ((n̂·R)² Dew - C) R - 2 (n̂·R) C n̂
                coeff_R = rn2 * Dew - C
                coeff_n = -2.0 * rn * C
                gx_r += coeff_R * rx + coeff_n * dnx
                gy_r += coeff_R * ry + coeff_n * dny
                gz_r += coeff_R * rz + coeff_n * dnz
            end
        end
    end
    D = U.D
    val = D * real_sum + U.surface
    gx, gy, gz = D * gx_r, D * gy_r, D * gz_r
    kx, ky, kz, wk = U.kx, U.ky, U.kz, U.wk
    # bounds: kx, ky, kz, wk are constructed with identical length by prepare_interaction
    @inbounds for m in eachindex(wk, kx, ky, kz)
        kxm, kym, kzm, wm = kx[m], ky[m], kz[m], wk[m]
        s, c = sincos(kxm * dx + kym * dy + kzm * dz)
        val += wm * c
        ws = wm * s
        gx -= ws * kxm
        gy -= ws * kym
        gz -= ws * kzm
    end
    return (val, sgn * gx, sgn * gy, sgn * gz)
end

bead_term(::EwaldDipolar, rr) =
    throw(ArgumentError("EwaldDipolar is anisotropic; use bead_term_vec(U, dx, dy, dz)"))
pair_action(::EwaldDipolar, rr, rr′, dd, τ, λ) =
    throw(ArgumentError("EwaldDipolar is anisotropic; use bead_term_vec(U, dx, dy, dz)"))
pair_action_derivative(::EwaldDipolar, rr, rr′, dd, τ, λ) =
    throw(ArgumentError("EwaldDipolar is anisotropic; use bead_term_vec(U, dx, dy, dz)"))
