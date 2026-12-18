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

# N bosons without a pair interaction. A permutation cycle of k particles is one closed path
# of kM beads with the same time step, with partition function z_k and energy
# ε_k = -∂ ln z_k/∂β at fixed M. The canonical partition function follows from the recursion
# Z_n = (1/n) Σ_{k=1}^n z_k Z_{n-k}, Z_0 = 1, and the fraction of particles in cycles of
# length k is z_k Z_{N-k}/(N Z_N).

"""
Canonical partition functions `Z[n + 1] = Z_n` of n = 0..N ideal particles from the
closed-cycle weights `z(k)`: Z_n = (1/n) Σ_{k=1}^n z_k Z_{n-k}, Z_0 = 1.
"""
function canonical_partition_functions(z, N)
    Z = zeros(N + 1)
    Z[1] = 1.0
    for n in 1:N
        Z[n + 1] = sum(z(k) * Z[n - k + 1] for k in 1:n) / n
    end
    return Z
end

"""
Exact energy and cycle-length fractions of `N` ideal bosons from the cycle partition
functions `z(k)` and cycle energies `ε(k)`: returns `(energy, fractions)` with
`fractions[k]` the fraction of particles in permutation cycles of length k.
"""
function ideal_bosons(z, ε, N)
    Z, E = ideal_boson_ladder(z, ε, N)
    return E[N + 1], [z(k) * Z[N - k + 1] / (N * Z[N + 1]) for k in 1:N]
end

"""
Canonical partition functions `Z[n + 1]` and energies `E[n + 1]` of n = 0..N ideal bosons
from the cycle partition functions `z(k)` and cycle energies `ε(k)`, by the recursion above.
"""
function ideal_boson_ladder(z, ε, N)
    Z, D = canonical_partition_functions(z, N), zeros(N + 1)      # D[n + 1] = -∂Z_n/∂β
    for n in 1:N
        D[n + 1] = sum(z(k) * (ε(k) * Z[n - k + 1] + D[n - k + 1]) for k in 1:n) / n
    end
    return Z, D ./ Z
end

"""
Grand-canonical moments at chemical potential μ in the ensemble restricted to N ≤ capacity,
from the canonical partition functions `Z[n + 1]` and energies `E[n + 1]` of n = 0..capacity
particles: P(N) ∝ e^{βμN} Z_N. Returns `(; N, variance, energy, compressibility, P)` with
⟨N⟩, ⟨δN²⟩, ⟨E⟩, κ_T = βV⟨δN²⟩/⟨N⟩² for the volume `V` and `P[N + 1]` = P(N).
"""
function grand_canonical_moments(Z, E, β, μ; V)
    n = 0:(length(Z) - 1)
    P = grand_canonical_weights(Z, β, μ)
    N1, N2 = sum(n .* P), sum(n .^ 2 .* P)
    return (; N = N1, variance = N2 - N1^2, energy = sum(E .* P), compressibility = β * V * (N2 - N1^2) / N1^2, P)
end

"""
Probabilities `P[n + 1]` ∝ e^{βμn} Z_n of n = 0..capacity particles in the grand-canonical
ensemble restricted to N ≤ capacity, from the canonical partition functions `Z[n + 1]`.
"""
function grand_canonical_weights(Z, β, μ)
    w = [exp(β * μ * k) * Z[k + 1] for k in 0:(length(Z) - 1)]
    return w ./ sum(w)
end

"""Ideal bosons in the d-dimensional harmonic trap with the primitive action on M beads."""
function trapped_bosons(β, M, d, N)
    τ = β / M
    z(k) = exp(d * mode_lnz(periodic(k * M), τ, 1.0))
    ε(k) = d * k * mode_energy(periodic(k * M), τ, 1.0, k * M)
    return ideal_bosons(z, ε, N)
end

# N bosons with the pair potential κ r²/2: Σ_{p<q} |x_p - x_q|² = N Σ_p |x_p|² - N² |X|² with
# the centre of mass X, so the system is N ideal bosons in a trap of frequency
# ω′ = √(1 + Nκ) whose centre of mass, a closed ring of M beads under every permutation,
# has ω = 1 instead. The cycle fractions are those of the ideal bosons at ω′, and so is the
# distribution of the relative modes: Σ_{p<q} |x_p - x_q|² = N(Σ_p |x_p|² - N|X|²), with
# ⟨Σ_p |x_p|²⟩ = N Σ_k fₖ ⟨x²⟩ₖ over the fractions fₖ in cycles of length k, a cycle being one
# ring of kM beads, and N⟨|X|²⟩ the centre-of-mass ring at ω′.

# The cycle weights, energies and ⟨x²⟩ per bead of the N ideal bosons at ω′, and the shift of
# ln z and of the energy that replaces their centre of mass by one at ω = 1.
function pair_modes(β, M, d, N; κ)
    τ, ω = β / M, sqrt(1 + N * κ)
    z(k) = exp(d * mode_lnz(periodic(k * M), τ, ω))
    ε(k) = d * k * mode_energy(periodic(k * M), τ, ω, k * M)
    x2(k) = d * mode_x2(periodic(k * M), τ, ω, k * M, 1.0)
    lnz_shift = d * (mode_lnz(periodic(M), τ, 1.0) - mode_lnz(periodic(M), τ, ω))
    energy_shift = d * (mode_energy(periodic(M), τ, 1.0, M) - mode_energy(periodic(M), τ, ω, M))
    return z, ε, x2, lnz_shift, energy_shift
end

"""
Exact finite-M energy, ⟨|x_p - x_q|²⟩ per pair, fraction of particles in exchange cycles and
fractions of particles in cycles of length 1..N of `N` bosons in the trap with pair potential
κ r²/2. At κ = 0 the energy and fractions are those of `trapped_bosons(β, M, d, N)`.
"""
function pair_bosons(β, M, d, N; κ)
    z, ε, x2, _, energy_shift = pair_modes(β, M, d, N; κ)
    energy, fractions = ideal_bosons(z, ε, N)
    centre = d * mode_x2(periodic(M), β / M, sqrt(1 + N * κ), M, 1.0)
    relative = N * sum(f * x2(k) for (k, f) in pairs(fractions)) - centre
    return energy + energy_shift, 2relative / (N - 1), 1 - fractions[1], fractions
end

"""
Exact finite-M canonical partition functions `Z[n + 1]` and energies `E[n + 1]` of n = 0..`capacity`
bosons in the trap with pair potential κ r²/2.
"""
function pair_ladder(β, M, d, capacity; κ)
    Z, E = ones(capacity + 1), zeros(capacity + 1)
    for n in 1:capacity
        z, ε, _, lnz_shift, energy_shift = pair_modes(β, M, d, n; κ)
        Zn, En = ideal_boson_ladder(z, ε, n)
        Z[n + 1] = Zn[n + 1] * exp(lnz_shift)
        E[n + 1] = En[n + 1] + energy_shift
    end
    return Z, E
end

"""
    free_cycle(k, β, L, λ; twist = 0.0, mmax = 200) -> (; z, energy)

One coordinate of a free cycle of `k` particles on a ring of length `L`: the momentum sum
z_k = Σ_m e^{-kβλq²} over q = (2πm + twist)/L, and its energy ε_k = -∂ ln z_k/∂β =
k Σ λq² e^{-kβλq²}/z_k. Free links are sampled exactly for any M, and paths that wind
around the ring are included, so neither depends on M.
"""
function free_cycle(k, β, L, λ; twist = 0.0, mmax = 200)
    q2 = [λ * ((2π * m + twist) / L)^2 for m in (-mmax):mmax]
    z = sum(exp(-k * β * e) for e in q2)
    return (; z, energy = k * sum(e * exp(-k * β * e) for e in q2) / z)
end

"""Ideal bosons on the torus of side L in d dimensions (`free_cycle`)."""
function free_bosons(β, L, λ, d, N; mmax = 200)
    return ideal_bosons(k -> free_cycle(k, β, L, λ; mmax).z^d, k -> d * free_cycle(k, β, L, λ; mmax).energy, N)
end

"""
Exact winding statistics of `N` ideal bosons on the torus of side L in d dimensions: returns
`(W², P)` with W² = ⟨Σ_a W_a²⟩ and `P[W + wmax + 1]` the probability of winding W along one
coordinate. A twist φ of the boundary condition along one coordinate shifts its momenta to
(2πm + φ)/L and multiplies a configuration of winding W by e^{iφW}, so Z_N(φ)/Z_N(0) is the
characteristic function of W; it is inverted on 2 wmax + 1 angles.
"""
function free_boson_winding(β, L, λ, d, N; wmax = 12, mmax = 200)
    z1(k, φ) = free_cycle(k, β, L, λ; twist = φ, mmax).z
    Z(φ) = canonical_partition_functions(k -> z1(k, φ) * z1(k, 0.0)^(d - 1), N)[N + 1]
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
    Z, D = canonical_partition_functions(z, N), zeros(N + 1)      # D[n + 1] = Z_n''(0)
    for n in 1:N
        D[n + 1] = sum(curvature(k) * Z[n - k + 1] + z(k) * D[n - k + 1] for k in 1:n) / n
    end
    I = D[N + 1] / (β * Z[N + 1])
    I_cl = sum(z(k) * Z[N - k + 1] / Z[N + 1] * 2 * mode_x2(periodic(k * M), τ, 1.0, k * M, 1.0) for k in 1:N)
    return 1 - I / I_cl, I, I_cl
end

"""Exact finite-M rotational fraction of two distinguishable particles with a harmonic interaction."""
function trapped_pair_rotation(β, M, κ)
    τ = β / M
    frequencies = (1.0, relative_ω(κ))
    inertia(ω) = 2β / (2cosh(M * acosh(1 + (τ * ω)^2 / 2)) - 2)
    classical(ω) = 2 * mode_x2(periodic(M), τ, ω, M, 1.0)
    I = sum(inertia, frequencies)
    I_cl = sum(classical, frequencies)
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

# The cycle weights of the N ideal bosons at ω′, the shift of ln z and of the energy that
# replaces their centre of mass by one at ω = 1, as the pair potential does.
function ti_pair_modes(β, M, d, N; κ)
    τ, ω = β / M, sqrt(1 + N * κ)
    z(k) = exp(d * mode_lnz(periodic(k * M), τ, ti_frequency(τ, ω)))
    ε(k) = d * k * ti_mode_energy(periodic(k * M), τ, k * M, ω)
    lnz_shift = d * (mode_lnz(periodic(M), τ, ti_frequency(τ)) - mode_lnz(periodic(M), τ, ti_frequency(τ, ω)))
    energy_shift = d * (ti_mode_energy(periodic(M), τ, M) - ti_mode_energy(periodic(M), τ, M, ω))
    return z, ε, lnz_shift, energy_shift
end

"""
Exact energy and cycle-length fractions of `N` bosons in the trap with pair potential
κ r²/2 under Takahashi-Imada with the total force.
"""
function ti_pair_bosons(β, M, d, N; κ)
    z, ε, _, energy_shift = ti_pair_modes(β, M, d, N; κ)
    energy, fractions = ideal_bosons(z, ε, N)
    return energy + energy_shift, fractions
end

"""
Exact finite-M canonical partition functions `Z[n + 1]` and energies `E[n + 1]` of n = 0..`capacity`
bosons in the trap with pair potential κ r²/2 under Takahashi-Imada with the total force.
"""
function ti_pair_ladder(β, M, d, capacity; κ)
    Z, E = ones(capacity + 1), zeros(capacity + 1)
    for n in 1:capacity
        z, ε, lnz_shift, energy_shift = ti_pair_modes(β, M, d, n; κ)
        Zn, En = ideal_boson_ladder(z, ε, n)
        Z[n + 1] = Zn[n + 1] * exp(lnz_shift)
        E[n + 1] = En[n + 1] + energy_shift
    end
    return Z, E
end

"""The same for distinguishable particles: one mode at ω = 1 and N - 1 at ω′ per dimension."""
function ti_pair_energy(β, M, d, N; κ)
    τ, ω = β / M, sqrt(1 + N * κ)
    return d * (ti_mode_energy(periodic(M), τ, M) + (N - 1) * ti_mode_energy(periodic(M), τ, M, ω))
end

"""Richardson extrapolation in h² from a grid of spacing h (`coarse`) and h/2 (`fine`)."""
richardson(fine, coarse) = @. (4fine - coarse) / 3

"""
    relative_chain(kernel, β, M; n, X, bosons) -> (; energy, exchange)

Exact finite-M energy and exchange probability of two particles in `HarmonicTrap(1.0)` with
λ = 1/2 in one dimension, when the weight factorises into the centre of mass, a ring polymer
of frequency 1 (`mode_energy`), and the relative coordinate x = x₁ - x₂, whose chain has the
transfer matrix `kernel(τ, x)` on the grid `x` of `n` points of [-X, X] (odd `n`, so that
contact is a node). The exchange closes the relative chain onto -x:
Z = Tr K^M + Tr(P K^M). The energy is -∂ ln Z/∂β at fixed M, by a central difference in τ.
The kernel has kinks, so the grid sums are extrapolated in h² from n and 2n - 1 points.
"""
function relative_chain(kernel, β, M; n, X, bosons::Bool)
    isodd(n) || throw(ArgumentError("n must be odd, so that contact is a grid point"))
    τ, ϵ = β / M, 1.0e-4 * β / M
    function lnz(t, m)
        P = kernel(t, range(-X, X; length = m))^M
        Z1 = sum(P[i, i] for i in 1:m)
        Zx = bosons ? sum(P[i, m + 1 - i] for i in 1:m) : 0.0
        return (; total = log(Z1 + Zx), exchange = Zx / (Z1 + Zx))
    end
    at(m) = (; energy = -(lnz(τ + ϵ, m).total - lnz(τ - ϵ, m).total) / (2ϵ * M), exchange = lnz(τ, m).exchange)
    relative = map(richardson, at(2n - 1), at(n))
    return (; energy = relative.energy + mode_energy(periodic(M), τ, 1.0, M), relative.exchange)
end

# Chin action (docs/derivations.md §23). In the trap V = r²/2 with λ = 1/2 the potential term
# of bead j is U_j = (c_j + d_j (τω)²) ω² x²/2, harmonic with a frequency of its own on the odd
# and on the even slices. Two slices make one cell of the ring, whose Bloch modes of the cell
# angle φ have the determinant
#     D(φ) = (2 + u₁)(2 + u₂) - 2 - 2 cos φ,    u_j = τ² ω² (c_j + d_j τ² ω²),
# so that ln z = -½ Σ_φ ln D, and E = -∂ ln z/∂β at fixed M is (1/2M) Σ_φ ∂_τ D/D. The cell angles
# are φ = 4πk/M for the closed ring and (2k + 1) 2π/M for the ring closed onto -x, k < M/2.
chin_cell_angles(M, closed::Bool) = closed ? (4π * k / M for k in 0:(M ÷ 2 - 1)) : ((2k + 1) * 2π / M for k in 0:(M ÷ 2 - 1))

function chin_cell(τ, ω, α)
    (c₁, d₁), (c₂, d₂) = PathIntegralMonteCarlo.slice_weights(Chin(; α), 1), PathIntegralMonteCarlo.slice_weights(Chin(; α), 2)
    u(c, d) = τ^2 * ω^2 * (c + d * τ^2 * ω^2)
    du(c, d) = 2τ * ω^2 * c + 4τ^3 * ω^4 * d
    return u(c₁, d₁), u(c₂, d₂), du(c₁, d₁), du(c₂, d₂)
end

chin_mode_lnz(φs, τ, ω, α) = begin
    u₁, u₂, _, _ = chin_cell(τ, ω, α)
    -0.5 * sum(log((2 + u₁) * (2 + u₂) - 2 - 2cos(φ)) for φ in φs)
end

function chin_mode_energy(φs, τ, ω, M, α)
    u₁, u₂, v₁, v₂ = chin_cell(τ, ω, α)
    return sum((v₁ * (2 + u₂) + v₂ * (2 + u₁)) / ((2 + u₁) * (2 + u₂) - 2 - 2cos(φ)) for φ in φs) / (2M)
end

"""Exact finite-M energy of one particle in a d-dimensional harmonic trap under the Chin action."""
chin_energy_1(β, M, d, α) = d * chin_mode_energy(chin_cell_angles(M, true), β / M, 1.0, M, α)

"""Probability of the exchanged permutation for two bosons in the trap under the Chin action."""
function chin_exchange_probability(β, M, d, α)
    τ = β / M
    a = d * chin_mode_lnz(chin_cell_angles(M, true), τ, 1.0, α)
    b = d * chin_mode_lnz(chin_cell_angles(M, false), τ, 1.0, α)
    return 1 / (1 + exp(a - b))
end

"""Exact finite-M energy of two bosons in the trap under the Chin action: the centre of mass is periodic, the relative coordinate periodic or antiperiodic."""
function chin_energy_2bosons(β, M, d, α)
    τ = β / M
    p = chin_exchange_probability(β, M, d, α)
    E(closed) = d * chin_mode_energy(chin_cell_angles(M, closed), τ, 1.0, M, α)
    return E(true) + (1 - p) * E(true) + p * E(false)
end

"""
Exact finite-M bead variances `(x2_odd, x2_even)` of a one-dimensional harmonic mode of
frequency `ω` and mass `m` on the Chin two-site-cell ring of `M` beads with cell angles `φs`.
"""
function chin_mode_x2(φs, τ, ω, M, α, m = 1.0)
    u₁, u₂, _, _ = chin_cell(τ, ω, α)
    D(φ) = (2 + u₁) * (2 + u₂) - 2 - 2cos(φ)
    x2_1 = (2τ / (m * M)) * sum((2 + u₂) / D(φ) for φ in φs)
    x2_2 = (2τ / (m * M)) * sum((2 + u₁) / D(φ) for φ in φs)
    return x2_1, x2_2
end

"""Slice weights `c_j` and position-shift scales `s_j = 1 + (d_j / c_j) (τω)²` on odd and even slices (λ = 1/2)."""
function chin_shift_scales(τ, ω, α)
    (c₁, d₁), (c₂, d₂) = PathIntegralMonteCarlo.slice_weights(Chin(; α), 1), PathIntegralMonteCarlo.slice_weights(Chin(; α), 2)
    return (c₁, 1 + (d₁ / c₁) * (τ * ω)^2), (c₂, 1 + (d₂ / c₂) * (τ * ω)^2)
end

"""Exact finite-M weighted shifted variance ½(c₁ s₁² ⟨x_odd²⟩ + c₂ s₂² ⟨x_even²⟩) of one Chin harmonic mode."""
function chin_shifted_x2(φs, τ, ω, M, α, m = 1.0)
    x2_1, x2_2 = chin_mode_x2(φs, τ, ω, M, α, m)
    (c₁, s₁), (c₂, s₂) = chin_shift_scales(τ, ω, α)
    return 0.5 * (c₁ * s₁^2 * x2_1 + c₂ * s₂^2 * x2_2)
end

"""Exact finite-M 1D bin-averaged density of one particle in HarmonicTrap(1.0) under Chin(; α)."""
function chin_density_1d(xs, β, M, α)
    τ = β / M
    Δ = step(xs)
    x2_1, x2_2 = chin_mode_x2(chin_cell_angles(M, true), τ, 1.0, M, α, 1.0)
    (c₁, s₁), (c₂, s₂) = chin_shift_scales(τ, 1.0, α)
    v₁, v₂ = s₁^2 * x2_1, s₂^2 * x2_2
    bin_prob(x, v) = 0.5 * (erf((x + Δ / 2) / sqrt(2v)) - erf((x - Δ / 2) / sqrt(2v))) / Δ
    return [0.5 * (c₁ * bin_prob(x, v₁) + c₂ * bin_prob(x, v₂)) for x in xs]
end

"""Exact finite-M pair exchange probability of two bosons with pair potential κ r²/2 under Chin."""
function chin_pair_exchange_probability(β, M, d, α, κ)
    τ, ω = β / M, relative_ω(κ)
    a = d * chin_mode_lnz(chin_cell_angles(M, true), τ, ω, α)
    b = d * chin_mode_lnz(chin_cell_angles(M, false), τ, ω, α)
    return 1 / (1 + exp(a - b))
end

"""Exact finite-M energy of two particles with pair potential κ r²/2 under Chin with the total force."""
function chin_energy_2(β, M, d, α; κ, bosons::Bool)
    τ, ω = β / M, relative_ω(κ)
    E_com = d * chin_mode_energy(chin_cell_angles(M, true), τ, 1.0, M, α)
    E_per = d * chin_mode_energy(chin_cell_angles(M, true), τ, ω, M, α)
    bosons || return E_com + E_per
    p = chin_pair_exchange_probability(β, M, d, α, κ)
    return E_com + (1 - p) * E_per + p * d * chin_mode_energy(chin_cell_angles(M, false), τ, ω, M, α)
end

"""Exact finite-M weighted shifted ⟨|x̃₁ - x̃₂|²⟩ of two particles with pair potential κ r²/2 under Chin."""
function chin_pair_r2(β, M, d, α; κ, bosons::Bool)
    τ, ω = β / M, relative_ω(κ)
    x2_per = d * chin_shifted_x2(chin_cell_angles(M, true), τ, ω, M, α, 0.5)
    p = bosons ? chin_pair_exchange_probability(β, M, d, α, κ) : 0.0
    return (1 - p) * x2_per + p * d * chin_shifted_x2(chin_cell_angles(M, false), τ, ω, M, α, 0.5)
end

"""
Exact finite-M `PairCorrelation` of two particles in the 2D trap with pair potential κ r²/2
under Chin, on bins of width `Δ` centred at `rs` in a box of side `L`. On the slices of each
parity the shifted relative coordinate is a Gaussian with the variance s_j² ⟨x_j²⟩ of each
component, so the radial bin probability is exp(-a²/2v) - exp(-b²/2v), and the estimator weighs
the parities by c_j: g = L² (c₁ P₁ + c₂ P₂) / (2 V_shell).
"""
function chin_pair_correlation_2d(rs, Δ, L, β, M, α; κ, bosons::Bool)
    τ, ω = β / M, relative_ω(κ)
    (c₁, s₁), (c₂, s₂) = chin_shift_scales(τ, ω, α)
    p = bosons ? chin_pair_exchange_probability(β, M, 2, α, κ) : 0.0
    v(closed) = (s₁^2, s₂^2) .* chin_mode_x2(chin_cell_angles(M, closed), τ, ω, M, α, 0.5)
    vper, vanti = v(true), v(false)
    shell(r, w) = exp(-(r - Δ / 2)^2 / 2w) - exp(-(r + Δ / 2)^2 / 2w)
    P(r, j) = (1 - p) * shell(r, vper[j]) + p * shell(r, vanti[j])
    return [L^2 * (c₁ * P(r, 1) + c₂ * P(r, 2)) / (2π * ((r + Δ / 2)^2 - (r - Δ / 2)^2)) for r in rs]
end

function chin_pair_modes(β, M, d, N, α; κ)
    τ, ω = β / M, sqrt(1 + N * κ)
    z(k) = exp(d * chin_mode_lnz(chin_cell_angles(k * M, true), τ, ω, α))
    ε(k) = d * k * chin_mode_energy(chin_cell_angles(k * M, true), τ, ω, k * M, α)
    lnz_shift = d * (chin_mode_lnz(chin_cell_angles(M, true), τ, 1.0, α) - chin_mode_lnz(chin_cell_angles(M, true), τ, ω, α))
    energy_shift = d * (chin_mode_energy(chin_cell_angles(M, true), τ, 1.0, M, α) - chin_mode_energy(chin_cell_angles(M, true), τ, ω, M, α))
    return z, ε, lnz_shift, energy_shift
end

"""Exact energy and cycle-length fractions of `N` bosons in the trap with pair potential κ r²/2 under Chin."""
function chin_pair_bosons(β, M, d, N, α; κ)
    z, ε, _, energy_shift = chin_pair_modes(β, M, d, N, α; κ)
    energy, fractions = ideal_bosons(z, ε, N)
    return energy + energy_shift, fractions
end

"""Exact finite-M canonical partition functions and energies of n = 0..capacity bosons with pair potential κ r²/2 under Chin."""
function chin_pair_ladder(β, M, d, capacity, α; κ)
    Z, E = ones(capacity + 1), zeros(capacity + 1)
    for n in 1:capacity
        z, ε, lnz_shift, energy_shift = chin_pair_modes(β, M, d, n, α; κ)
        Zn, En = ideal_boson_ladder(z, ε, n)
        Z[n + 1] = Zn[n + 1] * exp(lnz_shift)
        E[n + 1] = En[n + 1] + energy_shift
    end
    return Z, E
end

"""Ideal bosons in the d-dimensional harmonic trap under the Chin action on M beads."""
function chin_trapped_bosons(β, M, d, N, α)
    τ = β / M
    z(k) = exp(d * chin_mode_lnz(chin_cell_angles(k * M, true), τ, 1.0, α))
    ε(k) = d * k * chin_mode_energy(chin_cell_angles(k * M, true), τ, 1.0, k * M, α)
    return ideal_bosons(z, ε, N)
end

"""
Exact finite-M non-classical rotational inertia of `N` ideal bosons in the d-dimensional
harmonic trap under the Chin action: returns `(fraction, I, I_cl)` with `I_cl` evaluated at
the weighted shifted beads.
"""
function chin_trapped_bosons_rotation(β, M, d, N, α)
    τ = β / M
    u₁, u₂, _, _ = chin_cell(τ, 1.0, α)
    ψ = acosh(1 + u₁ + u₂ + u₁ * u₂ / 2)
    plane(k) = 1 / (2cosh((k * M ÷ 2) * ψ) - 2)
    axial(k) = d == 3 ? exp(chin_mode_lnz(chin_cell_angles(k * M, true), τ, 1.0, α)) : 1.0
    z(k) = plane(k) * axial(k)
    curvature(k) = 2 * (k * β)^2 * plane(k) * z(k)
    Z, D = canonical_partition_functions(z, N), zeros(N + 1)
    for n in 1:N
        D[n + 1] = sum(curvature(k) * Z[n - k + 1] + z(k) * D[n - k + 1] for k in 1:n) / n
    end
    I = D[N + 1] / (β * Z[N + 1])
    I_cl = sum(z(k) * Z[N - k + 1] / Z[N + 1] * 2 * chin_shifted_x2(chin_cell_angles(k * M, true), τ, 1.0, k * M, α, 1.0) for k in 1:N)
    return 1 - I / I_cl, I, I_cl
end
