# Pair potentials defined through the public extension interface, and exact references for
# `PairPotentialInteraction`, none of which evaluates the package's squaring.
using PIMC, LinearAlgebra
using SpecialFunctions: besselix

"""Harmonic pair potential κr²/2, whose relative propagator is the Mehler kernel."""
struct HarmonicPairPotential <: PIMC.AbstractPairPotential
    κ::Float64
end
PIMC.pair_potential(V::HarmonicPairPotential, r::Float64) = V.κ * r^2 / 2

"""Hard core of radius `a` and no potential outside it: hard rods in one dimension, hard spheres in three."""
struct HardCorePotential <: PIMC.AbstractPairPotential
    a::Float64
end
PIMC.pair_potential(::HardCorePotential, ::Float64) = 0.0
PIMC.core_radius(V::HardCorePotential) = V.a

"""Soft Gaussian repulsion g exp(-r²/(2s²))."""
struct GaussianPairPotential <: PIMC.AbstractPairPotential
    g::Float64
    s::Float64
end
PIMC.pair_potential(V::GaussianPairPotential, r::Float64) = V.g * exp(-r^2 / (2V.s^2))

"""Inverse-square repulsion g/r², which diverges at the origin without a declared core (`Inf` at r = 0)."""
struct InverseSquarePotential <: PIMC.AbstractPairPotential
    g::Float64
end
PIMC.pair_potential(V::InverseSquarePotential, r::Float64) = V.g / r^2

"""Lennard-Jones potential 4(r⁻¹² - r⁻⁶) as commonly written, `NaN` at r = 0."""
struct LennardJonesPotential <: PIMC.AbstractPairPotential end
PIMC.pair_potential(::LennardJonesPotential, r::Float64) = 4 * ((1 / r)^12 - (1 / r)^6)

"""`V` cut off at `rc`: V(r) for r ≤ rc and 0 beyond."""
struct CutPairPotential{P <: PIMC.AbstractPairPotential} <: PIMC.AbstractPairPotential
    V::P
    rc::Float64
end
PIMC.pair_potential(C::CutPairPotential, r::Float64) = r <= C.rc ? PIMC.pair_potential(C.V, r) : 0.0

"""
    harmonic_pair_action(κ, λ, τ, dim, rr, rr′, dd) -> Float64

ln(ρ/ρ₀) of the relative coordinate for H = -2λ∇² + κr²/2 in `dim` dimensions, from the
Mehler kernel with mass μ = 1/(4λ) and frequency ω = √(4λκ), over the free propagator of
diffusion constant 2λ.
"""
function harmonic_pair_action(κ, λ, τ, dim, rr, rr′, dd)
    μ, ω = 1 / (4λ), sqrt(4λ * κ)
    x = ω * τ
    rdot = (rr + rr′ - dd) / 2
    return dim / 2 * log(x / sinh(x)) - μ * ω * ((rr + rr′) * cosh(x) - 2rdot) / (2sinh(x)) + μ * dd / (2τ)
end

"""
    inverse_square_pair_action(g, λ, τ, dim, rr, rr′, dd) -> Float64

ln(ρ/ρ₀) of the relative coordinate for H = -2λ∇² + g/r² in `dim` dimensions, a link on one
side of contact in one. Each partial wave is the free radial propagator of the order
ν = √((n + (dim - 2)/2)² + g/(2λ)), so with z = r r′/(2σ), σ = 2λτ,
ρ/ρ₀ = (4πσ)^(dim/2) (r r′)^(-(dim-1)/2) √(r r′)/(2σ) e^{z(1 - cos θ)} Σₙ wₙ(θ) e⁻ᶻ I_ν(z),
with wₙ the angular weights of a partial-wave sum (1 in one dimension).
"""
function inverse_square_pair_action(g, λ, τ, dim, rr, rr′, dd)
    σ = 2λ * τ
    r, r′ = sqrt(rr), sqrt(rr′)
    z = r * r′ / (2σ)
    x = dim == 1 ? 1.0 : clamp((rr + rr′ - dd) / (2r * r′), -1.0, 1.0)
    total = 0.0
    p0, p1 = 1.0, x   # Legendre polynomials of order n - 1 and n
    for n in 0:(dim == 1 ? 0 : 10_000)
        if n >= 2
            p0, p1 = p1, ((2n - 1) * x * p1 - (n - 1) * p0) / n
        end
        weight = dim == 1 ? 1.0 : dim == 2 ? (n == 0 ? 1.0 : 2cos(n * acos(x))) / (2π) : (2n + 1) * (n == 0 ? 1.0 : p1) / (4π)
        term = weight * besselix(sqrt((n + (dim - 2) / 2)^2 + g / (2λ)), z)
        total += term
        n > 2z + 20 && abs(term) < 1.0e-20 && break
    end
    return log((4π * σ)^(dim / 2) / (r * r′)^((dim - 1) / 2) * sqrt(r * r′) / (2σ) * exp(z * (1 - x)) * total)
end

"""
    hard_core_trap_levels(a; dim, n, R = 12.0) -> Vector{Float64}

The s-wave levels of the relative coordinate of two particles in `HarmonicTrap(1.0)` with
λ = 1/2 and a hard core of radius `a` in `dim` = 2 or 3 dimensions: for u = r^((dim-1)/2) R,
-u″ + (r²/4 + (dim - 1)(dim - 3)/(4r²)) u = E u on (a, R) with u(a) = u(R) = 0, by
second-order finite differences on n and 2n interior points extrapolated in h².
"""
function hard_core_trap_levels(a; dim, n, R = 12.0)
    function levels(m)
        h = (R - a) / (m + 1)
        r = [a + i * h for i in 1:m]
        return eigvals(SymTridiagonal(2 / h^2 .+ r .^ 2 ./ 4 .+ (dim - 1) * (dim - 3) ./ (4 .* r .^ 2), fill(-1 / h^2, m - 1)))[1:4]
    end
    coarse, fine = levels(n), levels(2n + 1)   # h halves exactly
    return (4fine .- coarse) ./ 3
end

"""
    swave_transfer_levels(U, τ; dim, a, R, n, ny) -> Vector{Float64}

The four lowest s-wave levels -ln(eigenvalue)/τ of the relative transfer matrix of two
particles in `HarmonicTrap(1.0)` with λ = 1/2 in `dim` = 2 or 3 dimensions, for the pair
action of the prepared interaction `U` and the primitive trap action of the relative
coordinate, e^{-τr²/8} on each end, on n radii in (a, R]. In three dimensions
k₀(r, r′) = 2π r r′ ∫ dx e^{-τ(r² + r′²)/8} ρ₀ e^{u} over cos θ = x, with the angular
integral in y = (1 - x) r r′/(2σ), where the free factor is e⁻ʸ, over [0, min(r r′/σ, 40)],
by Simpson's rule on ny intervals in s = √y, which is proportional to sin(θ/2), the angular
variable of the table. In two, k₀(r, r′) = √(r r′) ∫ dθ e^{-τ(r² + r′²)/8} ρ₀ e^{u} over the
full circle, by Simpson's rule on ny intervals in θ up to π or to where r r′ sin²(θ/2)/σ = 40.
The kernel has a kink at the core, so the radial sums are extrapolated in h² from n and 2n
radii.
"""
function swave_transfer_levels(U, τ; dim, a, R, n, ny)
    coarse, fine = swave_levels(U, τ, dim, a, R, n, ny), swave_levels(U, τ, dim, a, R, 2n, ny)
    return (4fine .- coarse) ./ 3
end

function swave_levels(U, τ, dim, a, R, n, ny)
    k₀ = dim == 3 ? only(partial_wave_kernels(U, τ, a, R, n, ny, 0)) : swave_kernel_2d(U, τ, a, R, n, ny)
    vals = sort(eigvals(Symmetric(k₀)); rev = true)
    return -log.(vals[1:4]) ./ τ
end

# The two-dimensional s-wave kernel of `swave_transfer_levels` on n radii of (a, R].
function swave_kernel_2d(U, τ, a, R, n, nθ)
    λ = 0.5
    σ = 2λ * τ
    h = (R - a) / n
    r = [a + i * h for i in 1:n]
    k = zeros(n, n)
    for j in 1:n, i in 1:j
        c = r[i] * r[j] / σ
        θmax = c > 40 ? 2asin(sqrt(40 / c)) : π
        dθ = θmax / nθ
        acc = 0.0
        for q in 0:nθ
            w = (q == 0 || q == nθ) ? 1.0 : (isodd(q) ? 4.0 : 2.0)
            η2 = sin(q * dθ / 2)^2
            dd = (r[i] - r[j])^2 + 4r[i] * r[j] * η2
            acc += w * exp(PIMC.pair_action(U, r[i]^2, r[j]^2, dd, τ, λ) - c * η2)
        end
        # h √(r r′) 2 ∫₀^π dθ (4πσ)⁻¹ e^{-(r - r′)²/(4σ) - c sin²(θ/2)} e^{u} e^{-τ(r² + r′²)/8}
        k[i, j] = k[j, i] = h * sqrt(r[i] * r[j]) * 2acc * dθ / 3 * exp(-(r[i] - r[j])^2 / (4σ) - τ * (r[i]^2 + r[j]^2) / 8) / (4π * σ)
    end
    return k
end

# The partial-wave kernels kₗ(r, r′) = 2π r r′ ∫ dx e^{-τ(r² + r′²)/8} ρ₀ e^{u} Pₗ(x), l ≤ lmax,
# of the relative chain on n radii of (a, R], with the angular integral as described for
# `swave_transfer_levels`.
function partial_wave_kernels(U, τ, a, R, n, ny, lmax)
    λ = 0.5
    σ = 2λ * τ
    h = (R - a) / n
    r = [a + i * h for i in 1:n]
    k = [zeros(n, n) for _ in 0:lmax]
    P = zeros(lmax + 1)
    acc = zeros(lmax + 1)
    for j in 1:n, i in 1:j
        z = r[i] * r[j] / (2σ)
        ds = sqrt(min(2z, 40.0)) / ny
        fill!(acc, 0.0)
        for q in 0:ny
            s = q * ds
            w = (q == 0 || q == ny) ? 1.0 : (isodd(q) ? 4.0 : 2.0)
            x = 1 - s^2 / z
            dd = (r[i] - r[j])^2 + 4σ * s^2
            f = w * 2s * exp(PIMC.pair_action(U, r[i]^2, r[j]^2, dd, τ, λ) - s^2)
            P[1] = 1.0
            lmax >= 1 && (P[2] = x)
            for l in 2:lmax
                P[l + 1] = ((2l - 1) * x * P[l] - (l - 1) * P[l - 1]) / l
            end
            acc .+= f .* P
        end
        # 2π r r′ (2σ/(r r′)) (4πσ)^(-3/2) e^{-(r - r′)²/(4σ)} ∫ dy e^{u - y} Pₗ
        c = h * 4π * σ * (4π * σ)^(-1.5) * exp(-(r[i] - r[j])^2 / (4σ) - τ * (r[i]^2 + r[j]^2) / 8) * ds / 3
        for l in 0:lmax
            k[l + 1][i, j] = k[l + 1][j, i] = c * acc[l + 1]
        end
    end
    return k
end

"""
    trapped_pair_transfer(prepare, β, M; n, X, bosons) -> (; energy, exchange)

Exact finite-M energy and exchange probability of two particles in `HarmonicTrap(1.0)` with
λ = 1/2 in one dimension, for the pair action of the prepared interaction `prepare(τ)` and
the primitive trap action, with the weight `System` samples. As for the contact pair
(`trapped_pair` in lieb_liniger.jl) the centre of mass is a ring polymer of frequency 1 and
the relative chain has the transfer matrix K(x, x′) = e^{-τx²/8} ρ₀(x - x′) e^{u(x, x′)}
e^{-τx′²/8} on `n` points of [-X, X] (odd n, contact on a node), closed onto -x for the
exchange. The energy is a central difference of ln Z in τ, over tables prepared at τ ± ϵ,
so it does not read `pair_action_derivative`. A hard core puts kinks into K at ±a, so the
grid sums are extrapolated in h² from n and 2n - 1 points.
"""
function trapped_pair_transfer(prepare, β, M; n, X, bosons::Bool)
    λ = 0.5
    τ, ϵ = β / M, 1.0e-4 * β / M
    tables = Dict(t => prepare(t) for t in (τ - ϵ, τ, τ + ϵ))
    function lnz(t, m)
        U = tables[t]
        x = range(-X, X; length = m)
        h = step(x)
        σ = 2λ * t
        K = [
            h * exp(-t * (xi^2 + xj^2) / 8 - (xi - xj)^2 / (4σ) + PIMC.pair_action(U, xi^2, xj^2, (xi - xj)^2, t, λ)) / sqrt(4π * σ)
                for xi in x, xj in x
        ]
        P = K^M
        Z1 = sum(P[i, i] for i in 1:m)
        Zx = bosons ? sum(P[i, m + 1 - i] for i in 1:m) : 0.0
        return (; total = log(Z1 + Zx), exchange = Zx / (Z1 + Zx))
    end
    function at(m)
        relative = -(lnz(τ + ϵ, m).total - lnz(τ - ϵ, m).total) / (2ϵ * M)
        return (; energy = relative, exchange = lnz(τ, m).exchange)
    end
    coarse, fine = at(n), at(2n - 1)
    rel = map((a, b) -> (4b - a) / 3, coarse, fine)
    return (; energy = rel.energy + mode_energy(periodic(M), τ, 1.0, M), exchange = rel.exchange)
end

"""
    trapped_pair_transfer_3d(prepare, β, M; a, R, n, ny, lmax) -> (; distinguishable, bosons, exchange)

Exact finite-M energies of two particles in `HarmonicTrap(1.0)` with λ = 1/2 in three
dimensions, distinguishable and bosons, and the exchange probability of the bosons, for the
pair action of the prepared interaction `prepare(τ)` with a hard core of radius `a` and the
primitive trap action. The centre of mass is a ring polymer of frequency 1 in each of the
three axes. The relative chain is expanded in partial waves (`partial_wave_kernels`): with K
the transfer matrix of `swave_transfer_levels`, kₗ(r, r′) = 2π r r′ ∫ dx K Pₗ(x) on n radii of (a, R], and
Z = Σₗ (2l + 1) Tr kₗᴹ, while the exchange closes the relative path onto -r, which adds
Σₗ (2l + 1) (-1)ˡ Tr kₗᴹ, up to l = `lmax`. The energy is a central difference of ln Z in τ
over tables prepared at τ ± ϵ, and the radial sums are extrapolated in h² from n and 2n radii.
"""
function trapped_pair_transfer_3d(prepare, β, M; a, R, n, ny, lmax)
    τ, ϵ = β / M, 1.0e-4 * β / M
    tables = Dict(t => prepare(t) for t in (τ - ϵ, τ, τ + ϵ))
    function lnz(t, m)
        k = partial_wave_kernels(tables[t], t, a, R, m, ny, lmax)
        traces = [tr(kl^M) for kl in k]
        Z1 = sum((2l + 1) * traces[l + 1] for l in 0:lmax)
        Zx = sum((2l + 1) * (-1)^l * traces[l + 1] for l in 0:lmax)
        return (; distinguishable = log(Z1), bosons = log(Z1 + Zx), exchange = Zx / (Z1 + Zx))
    end
    function at(m)
        lo, hi = lnz(τ - ϵ, m), lnz(τ + ϵ, m)
        return (;
            distinguishable = -(hi.distinguishable - lo.distinguishable) / (2ϵ * M),
            bosons = -(hi.bosons - lo.bosons) / (2ϵ * M), exchange = lnz(τ, m).exchange,
        )
    end
    coarse, fine = at(n), at(2n)
    rel = map((c, f) -> (4f - c) / 3, coarse, fine)
    centre = 3 * mode_energy(periodic(M), τ, 1.0, M)
    return (; distinguishable = rel.distinguishable + centre, bosons = rel.bosons + centre, exchange = rel.exchange)
end
