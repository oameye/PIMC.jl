# Exact finite-M references for the primitive action. The comparison with them, `agrees`,
# is in calibration.jl, which every file that includes this one receives.
#
# Units ħ = m = 1 (λ = 1/2), harmonic trap V = r²/2. A Gaussian ring polymer mode with mass
# m and frequency ω has action Σⱼ [m (xⱼ₊₁ - xⱼ)²/2τ + τ m ω² xⱼ²/2]; its partition function,
# energy and ⟨x²⟩ depend on the boundary condition only through the mode angles θ:
# periodic θₖ = 2πk/M (closed ring), antiperiodic θₖ = (2k+1)π/M (ring closed onto -x).
include(joinpath(@__DIR__, "calibration.jl"))

periodic(M) = (2π * k / M for k in 0:(M - 1))
antiperiodic(M) = ((2k + 1) * π / M for k in 0:(M - 1))

mode_lnz(θs, τ, ω) = -0.5 * sum(log(2 - 2cos(θ) + (τ * ω)^2) for θ in θs)
mode_energy(θs, τ, ω, M) = (τ * ω^2 / M) * sum(1 / (2 - 2cos(θ) + (τ * ω)^2) for θ in θs)
mode_x2(θs, τ, ω, M, m) = (1 / M) * sum(τ / (m * (2 - 2cos(θ) + (τ * ω)^2)) for θ in θs)

"""Exact finite-M energy of one particle in a d-dimensional harmonic trap."""
exact_energy_1(β, M, d) = d * mode_energy(periodic(M), β / M, 1.0, M)

"""Two distinguishable particles in the trap: no exchange."""
exact_energy_2boltzmannons(β, M, d) = 2 * exact_energy_1(β, M, d)

# Two particles in the trap with pair potential U = κ r²/2, r = r₁ - r₂, separate into a
# centre of mass (mass 2, ω = 1, always periodic) and a relative coordinate (mass 1/2,
# ω² = 1 + 2κ), which is periodic for the identity and antiperiodic for the exchange.
relative_ω(κ) = sqrt(1 + 2κ)

"""Probability of the exchanged permutation for two bosons."""
function exchange_probability(β, M, d, κ = 0.0)
    τ, ω = β / M, relative_ω(κ)
    a = d * mode_lnz(periodic(M), τ, ω)
    b = d * mode_lnz(antiperiodic(M), τ, ω)
    return 1 / (1 + exp(a - b))
end

"""Exact finite-M energy of two particles in the trap with pair potential κ r²/2."""
function exact_energy_2(β, M, d; κ = 0.0, bosons::Bool)
    τ, ω = β / M, relative_ω(κ)
    E_com = d * mode_energy(periodic(M), τ, 1.0, M)
    E_per = d * mode_energy(periodic(M), τ, ω, M)
    bosons || return E_com + E_per
    p = exchange_probability(β, M, d, κ)
    return E_com + (1 - p) * E_per + p * d * mode_energy(antiperiodic(M), τ, ω, M)
end

exact_energy_2bosons(β, M, d) = exact_energy_2(β, M, d; bosons = true)

"""Exact finite-M ⟨|r₁ - r₂|²⟩ for two particles with pair potential κ r²/2."""
function exact_pair_r2(β, M, d; κ = 0.0, bosons::Bool)
    τ, ω = β / M, relative_ω(κ)
    x2_per = d * mode_x2(periodic(M), τ, ω, M, 0.5)
    bosons || return x2_per
    p = exchange_probability(β, M, d, κ)
    return (1 - p) * x2_per + p * d * mode_x2(antiperiodic(M), τ, ω, M, 0.5)
end

# Three particles in the trap with pair potential U = κ r²/2 on every pair: a centre of mass
# (ω = 1, periodic) and two relative modes of mass 1 with ω² = 1 + 3κ. A permutation turns
# the relative plane by eigenvalues e^{±iφ}, so its ring closes with the twisted angles
# θₖ = (2πk + φ)/M: φ = 0, 0 for the identity, 0, π for the three exchanges of two particles
# and ±2π/3 for the two cycles of three. The pair distance summed over the three pairs is
# 3 Σ |q|² over the relative modes q, so ⟨r²⟩ per pair is their Σ ⟨|q|²⟩.
twisted(M, φ) = ((2π * k + φ) / M for k in 0:(M - 1))

"""
Exact finite-M energy, ⟨|rₚ - r_q|²⟩ per pair and fraction of particles in exchange cycles
of three bosons with pair potential κ r²/2. At κ = 0 it equals `trapped_bosons(β, M, d, 3)`.
"""
function exact_3bosons(β, M, d; κ)
    τ, ω = β / M, sqrt(1 + 3κ)
    # (number of permutations, twist angles of the two relative modes, fraction exchanged)
    classes = ((1, (0.0, 0.0), 0.0), (3, (0.0, Float64(π)), 2 / 3), (2, (2π / 3, -2π / 3), 1.0))
    lnz = [d * sum(mode_lnz(twisted(M, φ), τ, ω) for φ in φs) for (_, φs, _) in classes]
    w = [n * exp(l - maximum(lnz)) for ((n, _, _), l) in zip(classes, lnz)]
    w ./= sum(w)
    E = d * mode_energy(periodic(M), τ, 1.0, M) +
        sum(wi * d * sum(mode_energy(twisted(M, φ), τ, ω, M) for φ in φs) for (wi, (_, φs, _)) in zip(w, classes))
    r2 = sum(wi * d * sum(mode_x2(twisted(M, φ), τ, ω, M, 1.0) for φ in φs) for (wi, (_, φs, _)) in zip(w, classes))
    exchanged = sum(wi * f for (wi, (_, _, f)) in zip(w, classes))
    return E, r2, exchanged
end

# N bosons without a pair interaction. A permutation cycle of k particles is one closed path
# of kM beads with the same time step, with partition function z_k and energy
# ε_k = -∂ ln z_k/∂β at fixed M. The canonical partition function follows from the recursion
# Z_n = (1/n) Σ_{k=1}^n z_k Z_{n-k}, Z_0 = 1, and the fraction of particles in cycles of
# length k is z_k Z_{N-k}/(N Z_N).

"""
Exact energy and cycle-length fractions of `N` ideal bosons from the cycle partition
functions `z(k)` and cycle energies `ε(k)`: returns `(energy, fractions)` with
`fractions[k]` the fraction of particles in permutation cycles of length k.
"""
function ideal_bosons(z, ε, N)
    Z, D = zeros(N + 1), zeros(N + 1)      # Z[n + 1] = Z_n, D[n + 1] = -∂Z_n/∂β
    Z[1] = 1.0
    for n in 1:N
        Z[n + 1] = sum(z(k) * Z[n - k + 1] for k in 1:n) / n
        D[n + 1] = sum(z(k) * (ε(k) * Z[n - k + 1] + D[n - k + 1]) for k in 1:n) / n
    end
    return D[N + 1] / Z[N + 1], [z(k) * Z[N - k + 1] / (N * Z[N + 1]) for k in 1:N]
end

"""Ideal bosons in the d-dimensional harmonic trap with the primitive action on M beads."""
function trapped_bosons(β, M, d, N)
    τ = β / M
    z(k) = exp(d * mode_lnz(periodic(k * M), τ, 1.0))
    ε(k) = d * k * mode_energy(periodic(k * M), τ, 1.0, k * M)
    return ideal_bosons(z, ε, N)
end

"""
Ideal bosons on the torus of side L in d dimensions. Free links are sampled exactly for any
M, and paths that wind around the box are included, so z_k is the sum over the momenta
2πm/L and does not depend on M.
"""
function free_bosons(β, L, λ, d, N; mmax = 200)
    q2(m) = λ * (2π * m / L)^2
    z1(k) = sum(exp(-k * β * q2(m)) for m in (-mmax):mmax)
    e1(k) = sum(k * q2(m) * exp(-k * β * q2(m)) for m in (-mmax):mmax) / z1(k)
    return ideal_bosons(k -> z1(k)^d, k -> d * e1(k), N)
end

"""
Exact winding statistics of `N` ideal bosons on the torus of side L in d dimensions: returns
`(W², P)` with W² = ⟨Σ_a W_a²⟩ and `P[W + wmax + 1]` the probability of winding W along one
coordinate. A twist φ of the boundary condition along one coordinate shifts its momenta to
(2πm + φ)/L and multiplies a configuration of winding W by e^{iφW}, so Z_N(φ)/Z_N(0) is the
characteristic function of W; it is inverted on 2 wmax + 1 angles.
"""
function free_boson_winding(β, L, λ, d, N; wmax = 12, mmax = 200)
    z1(k, φ) = sum(exp(-k * β * λ * ((2π * m + φ) / L)^2) for m in (-mmax):mmax)
    function Z(φ)
        Zn = zeros(N + 1)
        Zn[1] = 1.0
        for n in 1:N
            Zn[n + 1] = sum(z1(k, φ) * z1(k, 0.0)^(d - 1) * Zn[n - k + 1] for k in 1:n) / n
        end
        return Zn[N + 1]
    end
    K = 2 * wmax + 1
    χ = [Z(2π * j / K) / Z(0.0) for j in 0:(K - 1)]
    P = [sum(χ[j + 1] * cos(2π * j * W / K) for j in 0:(K - 1)) / K for W in (-wmax):wmax]
    return d * sum(W^2 * P[W + wmax + 1] for W in (-wmax):wmax), P
end

"""
Exact finite-M non-classical rotational inertia of `N` ideal bosons in the d-dimensional
harmonic trap (d = 2 or 3), for the rotation in the plane of the first two coordinates:
returns `(fraction, I, I_cl)` with fraction = 1 - I/I_cl. The trap and the kinetic energy
commute with L_z, so the rotating path integral is Z_M(ω) = Tr[ρ_τ^M e^{βωL_z}] with ρ_τ the
primitive one-step operator. In the plane a cycle of n = kM beads is one complex mode
u = x + i·y whose closing link is turned by the angle -ikβω, so its weight is
Π_j 1/(2cosh φ - 2cos((2πj - ikβω)/n)) = 1/(2cosh(nφ) - 2cosh(kβω)) with 2cosh φ = 2 + τ²,
and z_k''(0) = 2k²β² z_plane z_k. I = Z_N''/(βZ_N) from the recursion, and
I_cl = ⟨Σ r⊥²⟩ from the bead variance of each cycle (m = 1).
"""
function trapped_bosons_rotation(β, M, d, N)
    τ = β / M
    φ = acosh(1 + τ^2 / 2)
    plane(k) = 1 / (2cosh(k * M * φ) - 2)
    axial(k) = d == 3 ? exp(mode_lnz(periodic(k * M), τ, 1.0)) : 1.0
    z(k) = plane(k) * axial(k)
    curvature(k) = 2 * (k * β)^2 * plane(k) * z(k)
    Z, D = zeros(N + 1), zeros(N + 1)      # Z[n + 1] = Z_n(0), D[n + 1] = Z_n''(0)
    Z[1] = 1.0
    for n in 1:N
        Z[n + 1] = sum(z(k) * Z[n - k + 1] for k in 1:n) / n
        D[n + 1] = sum(curvature(k) * Z[n - k + 1] + z(k) * D[n - k + 1] for k in 1:n) / n
    end
    I = D[N + 1] / (β * Z[N + 1])
    I_cl = sum(z(k) * Z[N - k + 1] / Z[N + 1] * 2 * mode_x2(periodic(k * M), τ, 1.0, k * M, 1.0) for k in 1:N)
    return 1 - I / I_cl, I, I_cl
end

# Takahashi-Imada action (docs/derivations.md §17). In the trap V = r²/2 with λ = 1/2 the
# effective potential W = V + (τ²λ/12)|∇V|² = a r²/2 with a = 1 + τ²/12 is again harmonic, so
# every reference above holds with the frequency ω = √a. The frequency depends on τ, which
# adds ½ (dω²/dτ) τ ⟨x²⟩ = (τ²/12)⟨x²⟩ per coordinate to -∂ ln z/∂β at fixed M, and position
# observables are read at the shifted bead x̃ = a x.
# A mode of frequency ω has W = a ω² x²/2 with a = 1 + τ²ω²/12, and the added term is
# (τ²ω⁴/12)⟨x²⟩.
ti_scale(τ, ω = 1.0) = 1 + (τ * ω)^2 / 12
ti_frequency(τ, ω = 1.0) = ω * sqrt(ti_scale(τ, ω))
ti_mode_energy(θs, τ, M, ω = 1.0) = mode_energy(θs, τ, ti_frequency(τ, ω), M) + τ^2 * ω^4 / 12 * mode_x2(θs, τ, ti_frequency(τ, ω), M, 1.0)

"""Ideal bosons in the d-dimensional harmonic trap with the Takahashi-Imada action on M beads."""
function ti_trapped_bosons(β, M, d, N)
    τ = β / M
    z(k) = exp(d * mode_lnz(periodic(k * M), τ, sqrt(ti_scale(τ))))
    ε(k) = d * k * ti_mode_energy(periodic(k * M), τ, k * M)
    return ideal_bosons(z, ε, N)
end

"""Exact finite-M ⟨|x̃₁ - x̃₂|²⟩ at the shifted beads for two ideal bosons under Takahashi-Imada."""
function ti_pair_r2(β, M, d)
    τ = β / M
    ω = sqrt(ti_scale(τ))
    a = d * mode_lnz(periodic(M), τ, ω)
    b = d * mode_lnz(antiperiodic(M), τ, ω)
    p = 1 / (1 + exp(a - b))
    return ti_scale(τ)^2 * d * ((1 - p) * mode_x2(periodic(M), τ, ω, M, 0.5) + p * mode_x2(antiperiodic(M), τ, ω, M, 0.5))
end

# Two particles in the trap with the pair potential κ r²/2 under Takahashi-Imada with the
# total force (docs/derivations.md §17). Σ_p |F_p|² = 2X² + (1 + 2κ)² r²/2 in the centre of
# mass X and the relative coordinate r, so both stay harmonic modes, the centre of mass at
# ω = 1 and the relative coordinate at ω = √(1 + 2κ), each with its own scale a(ω). The
# shifted beads have the separation r̃ = a(ω) r.

"""Probability of the exchanged permutation for two bosons under Takahashi-Imada with the total force."""
function ti_exchange_probability(β, M, d, κ)
    τ = β / M
    Ω = ti_frequency(τ, relative_ω(κ))
    return 1 / (1 + exp(d * (mode_lnz(periodic(M), τ, Ω) - mode_lnz(antiperiodic(M), τ, Ω))))
end

"""Exact finite-M energy of two particles with pair potential κ r²/2 under Takahashi-Imada with the total force."""
function ti_energy_2(β, M, d; κ, bosons::Bool)
    τ, ω = β / M, relative_ω(κ)
    E_com = d * ti_mode_energy(periodic(M), τ, M)
    E_per = d * ti_mode_energy(periodic(M), τ, M, ω)
    bosons || return E_com + E_per
    p = ti_exchange_probability(β, M, d, κ)
    return E_com + (1 - p) * E_per + p * d * ti_mode_energy(antiperiodic(M), τ, M, ω)
end

"""Exact finite-M ⟨|x̃₁ - x̃₂|²⟩ at the shifted beads for the same system."""
function ti_pair_r2(β, M, d; κ, bosons::Bool)
    τ, ω = β / M, relative_ω(κ)
    Ω = ti_frequency(τ, ω)
    x2_per = d * mode_x2(periodic(M), τ, Ω, M, 0.5)
    p = bosons ? ti_exchange_probability(β, M, d, κ) : 0.0
    return ti_scale(τ, ω)^2 * ((1 - p) * x2_per + p * d * mode_x2(antiperiodic(M), τ, Ω, M, 0.5))
end

# N bosons with the pair potential κ r²/2: Σ_{p<q} |x_p - x_q|² = N Σ_p |x_p|² - N² |X|² with
# the centre of mass X, so the system is N ideal bosons in a trap of frequency
# ω′ = √(1 + Nκ) whose centre of mass, a closed ring of M beads under every permutation,
# has ω = 1 instead. The cycle fractions are those of the ideal bosons at ω′. The total force
# is F_p = ω′² x_p - Nκ X, diagonal in the same modes, so each mode keeps its own scale.

"""
Exact energy and cycle-length fractions of `N` bosons in the trap with pair potential
κ r²/2 under Takahashi-Imada with the total force.
"""
function ti_pair_bosons(β, M, d, N; κ)
    τ, ω = β / M, sqrt(1 + N * κ)
    z(k) = exp(d * mode_lnz(periodic(k * M), τ, ti_frequency(τ, ω)))
    ε(k) = d * k * ti_mode_energy(periodic(k * M), τ, k * M, ω)
    energy, fractions = ideal_bosons(z, ε, N)
    return energy + d * (ti_mode_energy(periodic(M), τ, M) - ti_mode_energy(periodic(M), τ, M, ω)), fractions
end

"""The same for distinguishable particles: one mode at ω = 1 and N - 1 at ω′ per dimension."""
function ti_pair_energy(β, M, d, N; κ)
    τ, ω = β / M, sqrt(1 + N * κ)
    return d * (ti_mode_energy(periodic(M), τ, M) + (N - 1) * ti_mode_energy(periodic(M), τ, M, ω))
end
