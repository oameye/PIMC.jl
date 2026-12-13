# Exact finite-M references of ideal bosons in the unit trap V = r²/2 with λ = 1/2 and the
# primitive action, for the thesis checks of Ch. 5. A closed ring of m beads at time step τ
# has the Gaussian modes θ = 2πk/m, with partition function and energy per dimension
#   ln z = -½ Σ_θ ln(2 - 2 cos θ + τ²),   ε = (τ/M) Σ_θ 1/(2 - 2 cos θ + τ²)  (-∂ ln z/∂β at fixed M),
# and ⟨x²⟩ averaged over the beads (1/m) Σ_θ τ/(2 - 2 cos θ + τ²). A cycle of k particles is a
# ring of kM beads, and the canonical energy follows from the recursion over cycle lengths,
# Z_n = (1/n) Σ_k z_k Z_{n-k}, Z_n E_n = (1/n) Σ_k z_k Z_{n-k} (ε_k + E_{n-k}).
ring_modes(m) = (2π * k / m for k in 0:(m - 1))
ring_lnz(m, τ) = -0.5 * sum(log(2 - 2cos(θ) + τ^2) for θ in ring_modes(m))
ring_energy(m, τ, M) = (τ / M) * sum(1 / (2 - 2cos(θ) + τ^2) for θ in ring_modes(m))
ring_x2(m, τ) = sum(τ / (2 - 2cos(θ) + τ^2) for θ in ring_modes(m)) / m

"""Exact finite-M energy of `N` ideal bosons in the `d`-dimensional unit trap, `β`, `M` beads."""
function trapped_boson_energy(β, M, d, N)
    τ = β / M
    z(k) = exp(d * ring_lnz(k * M, τ))
    ε(k) = d * ring_energy(k * M, τ, M)
    Z, D = zeros(N + 1), zeros(N + 1)
    Z[1] = 1.0
    for n in 1:N
        Z[n + 1] = sum(z(k) * Z[n - k + 1] for k in 1:n) / n
        D[n + 1] = sum(z(k) * (ε(k) * Z[n - k + 1] + D[n - k + 1]) for k in 1:n) / n
    end
    return D[N + 1] / Z[N + 1]
end

"""Energy of `N` ideal bosons in the `d`-dimensional unit trap in the continuum limit: Σ_k of the Bose recursion over e^{-kβ d/2}/(1 - e^{-kβ})^d."""
function trapped_boson_energy_continuum(β, d, N)
    z(k) = (exp(-k * β / 2) / (1 - exp(-k * β)))^d
    ε(k) = d * k * (1 / 2 + 1 / expm1(k * β))
    Z, D = zeros(N + 1), zeros(N + 1)
    Z[1] = 1.0
    for n in 1:N
        Z[n + 1] = sum(z(k) * Z[n - k + 1] for k in 1:n) / n
        D[n + 1] = sum(z(k) * (ε(k) * Z[n - k + 1] + D[n - k + 1]) for k in 1:n) / n
    end
    return D[N + 1] / Z[N + 1]
end
