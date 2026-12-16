# Exact finite-M references for the G sector of the worm algorithm (docs/derivations.md §12.5
# and §12.6), for ideal particles with λ = 1/2 unless λ is an argument.
#
# A G configuration whose head lies on a permutation cycle of k particles with gap g is an
# open chain of kM - g links; the other N - k particles form closed cycles. Every quantity
# below is a sum over (g, k) with the weight W_k(g) Z_{N-k}, where W_k(g) is the weight of the
# open chain and Z_n the canonical partition function of n ideal particles. For a potential
# that is a sum over the coordinates, W_k(g) and the closed-cycle weights z_k are products
# over the dimensions of one-coordinate chain weights, which come from the transfer matrix
# of `coordinate_chains` on a ring, from the Gaussian chains of the unbounded trap, or in
# closed form for free particles on a torus.
#
# Head-to-tail distribution (§12.6). With the head h and the tail t of the worm, the
# observables per gap g are the gap distribution P(g | G) and the Fourier moments
#
#     c_q(g) = ⟨cos(2πq (h_a - t_a)/L)⟩_g        (any axis a, q = 1, 2, ...)
#
# in the G sector. Both are bounded, and their period L makes them independent of the image
# the head-tail displacement is taken in. On a head cycle of k particles c_q(g) is the Fourier
# transform of the finite-M density matrix of the open chain, ρ(h, t; (kM - g)τ) with the
# potential on its beads, averaged over k. test/moves/worm_head_tail.jl samples them.
#
# The references use `canonical_partition_functions` and `free_cycle` of references.jl, which
# the including file loads.
using LinearAlgebra: I, dot, tr
using SpecialFunctions: erf
include(joinpath(@__DIR__, "replicas.jl"))

"""
Weights `W[g, k] = W_k(g) Z_{N-k} / Z_N` of the G configurations of `N` ideal particles with
gap g ≤ `mbar`, the largest gap of the worm, on a head cycle of k particles, from the closed-cycle weights `z(k)` and the
open-chain weights `open(ℓ)` of ℓ links, both in all dimensions.
"""
function g_configuration_weights(z, open, N; mbar, M)
    Z = canonical_partition_functions(z, N)
    return [open(k * M - g) * Z[N - k + 1] / Z[N + 1] for g in 1:mbar, k in 1:N]
end

"""
Exact probability of the G sector for `N` ideal bosons with `OpenClose(mbar; sector_weight)`
whose worms have the gaps 1..m̄:

    P(G)/P(Z) = w (4πλ m̄ τ)^(-d/2) / (N m̄) · Σ_g Σ_k W_k(g) Z_{N-k} / Z_N
"""
function sector_probability(z, open, N; sector_weight, mbar, λ, τ, d, M)
    W = g_configuration_weights(z, open, N; mbar, M)
    r = sector_weight * (4π * λ * mbar * τ)^(-d / 2) / (N * mbar) * sum(W)
    return r / (1 + r)
end

"""
Gap distribution `P[g]` = P(g | G) and head-to-tail moments `c[g, q]` = ⟨cos(2πq(h_a - t_a)/L)⟩
in the G sector of `N` ideal bosons with gaps 1..`mbar`. `z(k)` and `open(ℓ)` are as in
`sector_probability`, and `cosine(ℓ, q)` is the moment of one coordinate over an open chain
of ℓ links. Independent of the sector weight.
"""
function head_tail_reference(z, open, cosine, N; mbar, M, harmonics = 2)
    W = g_configuration_weights(z, open, N; mbar, M)
    P = vec(sum(W; dims = 2)) ./ sum(W)
    c = [sum(W[g, k] * cosine(k * M - g, q) for k in 1:N) / sum(W[g, :]) for g in 1:mbar, q in 1:harmonics]
    return P, c
end

"""
Chains of one coordinate on the ring [-L/2, L/2) with the potential `V` of that cell, by the
transfer matrix T = ρ_T(τ) e^{-τV} on `n` midpoints, for ℓ = 1..`links`:

- `closed[ℓ]` = Tr T^ℓ, the closed ring of ℓ links;
- `open[ℓ]` = ∫ e^{-τV(x₀)} (T^ℓ 1)(x₀) dx₀, the open chain of ℓ links and ℓ + 1 beads;
- `cosine[ℓ, q]` = ⟨cos(2πq(x₀ - x_ℓ)/L)⟩ over that open chain, for q = 1..`harmonics`.

Each sum over the grid is the Frobenius product of T^ℓ with a weight matrix built once.
"""
function coordinate_chains(V, τ, L, λ, links; n = 240, images = 6, harmonics = 2)
    dx = L / n
    x = [-L / 2 + (i - 0.5) * dx for i in 1:n]
    e = exp.(-τ .* V.(x))
    ρ(u) = sum(exp(-(u + m * L)^2 / (4 * λ * τ)) for m in (-images):images) / sqrt(4π * λ * τ)
    T = [ρ(x[i] - x[j]) * e[j] * dx for i in 1:n, j in 1:n]
    ends = [dx * e[i] for i in 1:n, j in 1:n]
    moments = [dx * e[i] * cos(2π * q / L * (x[i] - x[j])) for i in 1:n, j in 1:n, q in 1:harmonics]
    closed, open, cosine, P = zeros(links), zeros(links), zeros(links, harmonics), copy(T)
    for ℓ in 1:links
        ℓ > 1 && (P = P * T)
        closed[ℓ] = tr(P)
        open[ℓ] = dot(ends, P)
        for q in 1:harmonics
            cosine[ℓ, q] = dot(view(moments, :, :, q), P) / open[ℓ]
        end
    end
    return closed, open, cosine
end

# Trap of stiffness a, by default the unit trap, with λ = 1/2 in a periodic box of side L: the
# potential acts on the wrapped coordinate, V = a x²/2 on [-L/2, L/2).
ring_trap_chains(τ, L, links; stiffness = 1.0, kwargs...) = coordinate_chains(x -> stiffness * x^2 / 2, τ, L, 0.5, links; kwargs...)

function ring_trap_sector_probability(β, M, L, d, N; n = 240, kwargs...)
    τ = β / M
    closed, open, _ = ring_trap_chains(τ, L, N * M; n)
    return sector_probability(k -> closed[k * M]^d, ℓ -> open[ℓ]^d, N; λ = 0.5, τ, d, M, kwargs...)
end

function ring_trap_head_tail(β, M, L, d, N; mbar, n = 240, harmonics = 2)
    closed, open, cosine = ring_trap_chains(β / M, L, N * M; n, harmonics)
    return head_tail_reference(k -> closed[k * M]^d, ℓ -> open[ℓ]^d, (ℓ, q) -> cosine[ℓ, q], N; mbar, M, harmonics)
end

# Free particles on the torus: a closed cycle sums the momenta 2πm/L (`free_cycle`), an open chain of
# image-summed links integrates to the volume whatever its length, and its end-to-end
# displacement is distributed as ρ_T(ℓτ), whose Fourier coefficient is e^{-λℓτ(2πq/L)²}.
free_cosine(ℓ, q, τ, L, λ) = exp(-λ * ℓ * τ * (2π * q / L)^2)

function free_sector_probability(β, M, L, λ, d, N; kwargs...)
    return sector_probability(k -> free_cycle(k, β, L, λ).z^d, ℓ -> L^d, N; λ, τ = β / M, d, M, kwargs...)
end

function free_head_tail(β, M, L, λ, d, N; mbar, harmonics = 2)
    τ = β / M
    z(k) = free_cycle(k, β, L, λ).z^d
    return head_tail_reference(z, ℓ -> L^d, (ℓ, q) -> free_cosine(ℓ, q, τ, L, λ), N; mbar, M, harmonics)
end

# Unbounded trap with λ = 1/2: an open chain of ℓ links and n = ℓ + 1 beads is Gaussian with
# the tridiagonal precision matrix A, A_ii = (1 or 2)/τ + τω², A_i,i±1 = -1/τ.
open_chain_diagonal(i, n, τ, ω) = (i == 1 || i == n ? 1 / τ : 2 / τ) + τ * ω^2

"""Weight ∫ Π ρ₀(τ) e^{-τ Σ V} of the open Gaussian chain of ℓ links, by the continuant of A."""
function open_chain_weight(ℓ, τ, ω)
    n = ℓ + 1
    f0, f1 = 1.0, open_chain_diagonal(1, n, τ, ω)
    for i in 2:n
        f0, f1 = f1, open_chain_diagonal(i, n, τ, ω) * f1 - f0 / τ^2
    end
    return (2π * τ)^(-ℓ / 2) * (2π)^(n / 2) / sqrt(f1)
end

"""
Variance of the end-to-end displacement x₀ - x_ℓ of the open Gaussian chain of ℓ links,
v = uᵀA⁻¹u with u = e₁ - e_n, by a tridiagonal solve. One coordinate of the one-body density
matrix of the finite-M chain is then the Gaussian of this variance, and its Fourier moment at
wavenumber k is e^{-k²v/2}.
"""
function open_chain_end_variance(ℓ, τ, ω)
    n = ℓ + 1
    b = [i == 1 ? 1.0 : i == n ? -1.0 : 0.0 for i in 1:n]
    c, y = zeros(n), zeros(n)              # forward sweep of the Thomas algorithm
    off = -1 / τ
    denominator = open_chain_diagonal(1, n, τ, ω)
    c[1], y[1] = off / denominator, b[1] / denominator
    for i in 2:n
        denominator = open_chain_diagonal(i, n, τ, ω) - off * c[i - 1]
        c[i] = off / denominator
        y[i] = (b[i] - off * y[i - 1]) / denominator
    end
    for i in (n - 1):-1:1
        y[i] -= c[i] * y[i + 1]
    end
    return y[1] - y[n]
end

# G-sector estimators (§12.7). The Green's function of the plane wave k at the time gτ is
# G(k, gτ) = Σ_k′ W_k′(g) Z_{N-k′} ⟨cos(k·(h - t))⟩ / (Z_N L^d), the weights of
# `g_configuration_weights` summed over the head cycle with the moment of the head-tail
# displacement and divided by the volume; at k = 0 the moment is one, and the condensate
# fraction is G(0, τ)/N.

"""
Integer vectors of `d` components with |n| ≤ `nmax`, grouped by shell in order of increasing
|n|²: a vector of the shells, each a vector of its integer vectors.
"""
function momentum_shells_reference(d, nmax)
    vectors = vec([collect(Tuple(i)) for i in CartesianIndices(ntuple(_ -> (-nmax):nmax, d))])
    filter!(n -> sum(abs2, n) <= nmax^2, vectors)
    norms = sort(unique(sum(abs2, n) for n in vectors))
    return [filter(n -> sum(abs2, n) == q, vectors) for q in norms]
end

"""
Integer vectors of `d` components with |n_a| ≤ `nmax`, each its own row, with the first
component fastest: the rows of `GreensFunction(s, moves, MomentumGrid(); nmax)`.
"""
function momentum_grid_reference(d, nmax)
    return vec([[collect(Tuple(i))] for i in CartesianIndices(ntuple(_ -> (-nmax):nmax, d))])
end

"""
Green's function `G[i, g]` of the plane waves k = 2πn/L of the torus, averaged over the
vectors of each row i of `rows` (by default the shells of `momentum_shells_reference(d, nmax)`;
`momentum_grid_reference(d, nmax)` for the grid), at the times gτ, g = 1..`mbar`, of `N` ideal
bosons, in the layout of `distribution(GreensFunction(s, moves, momenta; nmax)).mean`. For a
potential that is a sum over the coordinates and even in each, the head-tail displacement of
an open chain of ℓ links is a product over the axes of one-coordinate chains whose sine
moments vanish, so ⟨cos(k·(h - t))⟩ = Π_a c_{a,|n_a|}^{(ℓ)}, with `cosines[a](ℓ, q)` the moment
⟨cos(2πq(h_a - t_a)/L)⟩ of coordinate a (c₀ = 1), the same `cosine` along every axis unless
given, and

    G(k, gτ) = Σ_k′ W_k′(g) Z_{N-k′} Π_a c_{a,|n_a|}^{(k′M-g)} / (Z_N L^d).

At the default `nmax = 0` it is the uniform mode alone, and `cosine` is never called.
"""
function greens_function_reference(
        z, open, N; mbar, M, volume, d = 1, nmax = 0, cosine = (ℓ, q) -> 1.0, cosines = ntuple(_ -> cosine, d),
        rows = momentum_shells_reference(d, nmax),
    )
    W = g_configuration_weights(z, open, N; mbar, M)
    moment(n, ℓ) = prod(n[a] == 0 ? 1.0 : cosines[a](ℓ, abs(n[a])) for a in eachindex(n))
    return [sum(W[g, k] * sum(moment(n, k * M - g) for n in row) / length(row) for k in 1:N) / volume for row in rows, g in 1:mbar]
end

"""Green's function of the trap `stiffness` x²/2 on the torus at the shells of |n| ≤ `nmax` and the gaps 1..`mbar`, as `greens_function_reference`."""
function ring_trap_greens_function(β, M, L, d, N; mbar, nmax = 0, n = 240, stiffness = 1.0)
    closed, open, moments = ring_trap_chains(β / M, L, N * M; n, harmonics = max(nmax, 1), stiffness)
    return greens_function_reference(k -> closed[k * M]^d, ℓ -> open[ℓ]^d, N; mbar, M, volume = L^d, d, nmax, cosine = (ℓ, q) -> moments[ℓ, q])
end

"""Green's function of free bosons on the torus, as `ring_trap_greens_function`."""
function free_greens_function(β, M, L, λ, d, N; mbar, nmax = 0)
    τ = β / M
    z(k) = free_cycle(k, β, L, λ).z^d
    return greens_function_reference(z, ℓ -> L^d, N; mbar, M, volume = L^d, d, nmax, cosine = (ℓ, q) -> free_cosine(ℓ, q, τ, L, λ))
end

"""
One-body density matrix n(r) = (1/N) ∫ G(x + r, x; τ) dx of `N` free bosons on the ring of
side `L` (one dimension), averaged over the `nbins` bins of |r| up to `rmax`. On a head cycle
of k particles the head-tail displacement of a gap of one link is distributed as ρ_T(r; (kM - 1)τ),
so n(r) = (L/N) Σ_k ρ_T(r; (kM - 1)τ) Z_{N-k}/Z_N, and the integral of ρ_T over the two halves
of a bin is a sum of error functions over the images.
"""
function free_ring_density_matrix(β, M, L, λ, N; nbins, rmax, images = 6)
    τ = β / M
    Z = canonical_partition_functions(k -> free_cycle(k, β, L, λ).z, N)
    Δ = rmax / nbins
    return map(1:nbins) do i
        a, b = (i - 1) * Δ, i * Δ
        sum(1:N) do k
            σ = sqrt(4λ * (k * M - 1) * τ)
            shell = sum(erf((b + m * L) / σ) - erf((a + m * L) / σ) for m in (-images):images) # both halves
            L / N * Z[N - k + 1] / Z[N + 1] * shell / (2Δ)
        end
    end
end

"""
One-body density matrix n(r) of `N` ideal bosons on the ring of side `L` with the potential
`V` of the cell, averaged over the `nbins` bins of |r| up to `rmax` = L/2, by the transfer
matrix of `coordinate_chains` on `n` midpoints. On a head cycle of k particles the head and the
tail of a gap of one link are the ends of an open chain of ℓ = kM - 1 links, whose weight with
the ends a distance r apart is the sum of e^{-τV(x_i)} (T^ℓ)_{ij} dx over the grid pairs at
that minimum-image distance, so

    n(r) = (1/N) Σ_k Z_{N-k}/Z_N · (mass of the chain of ℓ links in the bin) / (2Δ) .

The grid distances are multiples of dx = L/n; `n` is a multiple of 2·`nbins`, so the bin edges
lie on the grid, and a distance on an edge counts half in each bin it bounds (the trapezoid
rule, of second order like the midpoint grid). Distance 0 and the antipode L/2 count in full:
each is reached by half as many ordered pairs of grid points as any other distance, since its
two signs are one displacement on the ring.
"""
function chain_density_matrix(V, β, M, L, λ, N; nbins, n = 240, images = 6)
    τ = β / M
    dx = L / n
    x = [-L / 2 + (i - 0.5) * dx for i in 1:n]
    e = exp.(-τ .* V.(x))
    ρ(u) = sum(exp(-(u + m * L)^2 / (4 * λ * τ)) for m in (-images):images) / sqrt(4π * λ * τ)
    T = [ρ(x[i] - x[j]) * e[j] * dx for i in 1:n, j in 1:n]
    bins = distance_bins(n, nbins)
    P = Matrix{Float64}(I, n, n)
    mass = zeros(N * M, nbins)
    closed = zeros(N * M)
    for ℓ in 1:(N * M)
        P = P * T
        closed[ℓ] = tr(P)
        for c in CartesianIndices(P), (b, w) in bins[c]
            mass[ℓ, b] += w * dx * e[c[1]] * P[c]
        end
    end
    Z = canonical_partition_functions(k -> closed[k * M], N)
    Δ = L / 2 / nbins
    return [sum(Z[N - k + 1] / Z[N + 1] * mass[k * M - 1, b] for k in 1:N) / (N * 2Δ) for b in 1:nbins]
end

"""
The bins of |r| that the minimum-image distance of grid points i and j counts in, with its
weight, for `n` midpoints on the ring and `nbins` bins up to L/2 (`chain_density_matrix`).
"""
function distance_bins(n, nbins)
    rem(n, 2nbins) == 0 || throw(ArgumentError("n must be a multiple of 2 nbins"))
    per_bin = n ÷ (2nbins)
    # the grid distance in units of dx, at most n/2, and the bins it counts in with its weight
    return map(CartesianIndices((n, n))) do c
        m = abs(rem(c[1] - c[2], n, RoundNearest))
        b, r = divrem(m, per_bin)
        r != 0 ? ((b + 1, 1.0),) : m == 0 ? ((1, 1.0),) : b == nbins ? ((b, 1.0),) : ((b, 0.5), (b + 1, 0.5))
    end
end

"""
W(h, t) of `pair_density_matrix` from Q[a, b, a′, b′] = T^{M-1}((a, b), (a′, b′)), the link
`k` of one coordinate and the half weights `v` = e^{-τV/2} of the grid points.
"""
function end_weights(Q::Array{Float64, 4}, k::Matrix{Float64}, v::Vector{Float64})
    n = length(v)
    W = zeros(n, n)
    for t in 1:n, h in 1:n, y′ in 1:n, y in 1:n
        W[h, t] += v[h] * v[y] * k[y, y′] * v[t] * v[y′] * (Q[t, y′, h, y] + Q[t, y′, y, h])
    end
    return W
end

"""
One-body density matrix n(r) of two bosons on the ring of side `L` with the potential `V(x)`
and the pair potential `U(r)` of their minimum-image separation in the primitive action
(-τ/2 [U(r) + U(r′)] per pair of links), averaged over the `nbins` bins of |r| up to L/2, on
`n` midpoints per coordinate with the bins of `chain_density_matrix`. The pair is one point
X = (x₁, x₂) with the closed transfer matrix T = D (ρ_T ⊗ ρ_T) D, D = e^{-τ[V(x₁) + V(x₂) +
U(x₁ - x₂)]/2}. Particle 1 carries the worm; the gap of one link from the head h on slice j to
the tail t on slice j + 1 leaves particle 2's link alone on that slice, without the pair
action, which is the step

    A((h, y), (t, y′)) = e^{-τ[V(h) + V(y)]/2} ρ_T(y, y′) e^{-τ[V(t) + V(y′)]/2} .

The open chain closes onto particle 1 (head cycle of one) or, across the exchange S of the
two coordinates, onto particle 2 (head cycle of two), so the weight of the ends is

    W(h, t) = Σ_{y, y′} A((h, y), (t, y′)) [T^{M-1} (1 + S)]((t, y′), (h, y)) ,

and n(r) = (mass of W in the bin)/(2Δ · Tr[T^M (1 + S)]), since N Z₂ = Tr[T^M (1 + S)].
Without interactions this is the N = 2 value of `chain_density_matrix`.
"""
function pair_density_matrix(V, U, β, M, L, λ; nbins, n = 40, images = 6)
    τ = β / M
    dx = L / n
    x = [-L / 2 + (i - 0.5) * dx for i in 1:n]
    ρ(u) = sum(exp(-(u + m * L)^2 / (4 * λ * τ)) for m in (-images):images) / sqrt(4π * λ * τ)
    separation(u) = u - L * round(u / L)
    k = [ρ(x[i] - x[j]) * dx for i in 1:n, j in 1:n]
    v = exp.(-τ / 2 .* V.(x))
    # X = (a, b) at index a + (b - 1) n, the first coordinate running fastest
    D = vec([v[a] * v[b] * exp(-τ / 2 * U(separation(x[a] - x[b]))) for a in 1:n, b in 1:n])
    T = D .* kron(k, k) .* D'
    P = T^(M - 1)
    W = end_weights(reshape(P, n, n, n, n), k, v)
    swap = vec([a′ + (b′ - 1) * n for b′ in 1:n, a′ in 1:n]) # X = (a, b) → SX = (b, a)
    Z = tr(P * T) + dot(view(P, swap, :), T)
    mass = zeros(nbins)
    bins = distance_bins(n, nbins)
    for c in CartesianIndices(W), (b, w) in bins[c]
        mass[b] += w * dx * W[c]
    end
    return mass ./ (2 * (L / 2 / nbins) * Z)
end

"""
One-body density matrix n(r) of `N` free bosons on the square torus of side `L` (two
dimensions), averaged over the `nbins` annuli of |r| up to `rmax` ≤ L/2, as
`free_ring_density_matrix`: n(r) = (L²/N) Σ_k ρ_T(r; (kM - 1)τ) Z_{N-k}/Z_N, with ρ_T the
product of the image sums of the two coordinates. Each annulus integral is a midpoint sum in
polar coordinates over `nr` radii and `nθ` angles, divided by the area of the annulus; the
integrand is smooth, so the sum converges as the square of the steps.
"""
function free_torus_density_matrix(β, M, L, λ, N; nbins, rmax, nr = 200, nθ = 720, images = 6)
    τ = β / M
    Z = canonical_partition_functions(k -> free_cycle(k, β, L, λ).z^2, N)
    ρ1(u, t) = sum(exp(-(u + m * L)^2 / (4λ * t)) for m in (-images):images) / sqrt(4π * λ * t)
    Δ = rmax / nbins
    return map(1:nbins) do i
        a = (i - 1) * Δ
        dr, dθ = Δ / nr, 2π / nθ
        sum(1:N) do k
            t = (k * M - 1) * τ
            integral = sum(1:nr) do ir
                r = a + (ir - 0.5) * dr
                r * dr * dθ * sum(ρ1(r * cos((iθ - 0.5) * dθ), t) * ρ1(r * sin((iθ - 0.5) * dθ), t) for iθ in 1:nθ)
            end
            L^2 / N * Z[N - k + 1] / Z[N + 1] * integral / (π * ((a + Δ)^2 - a^2))
        end
    end
end

"""
Bound on the inverse acceptance of Close (docs/derivations.md §12.5) on a torus of side `L`
in `d` dimensions, with a potential of at most `vmax` on the cell and gaps 1..`mbar`:

    1/A_close ≤ max_g w (g/m̄)^{d/2} ρ̃_g(L/2)^{-d} e^{τ(g-1)vmax},  ρ̃_g(u) = Σ_n e^{-(u+nL)²/(4λgτ)}

A G configuration closes at each attempt with at least the inverse of this probability, so
the time spent in G has every moment.
"""
function close_ratio_bound(; L, λ, τ, d, sector_weight, mbar, vmax, images = 6)
    return maximum(1:mbar) do g
        ρ̃ = sum(exp(-(L / 2 + m * L)^2 / (4λ * g * τ)) for m in (-images):images)
        sector_weight * (g / mbar)^(d / 2) * ρ̃^(-d) * exp(τ * (g - 1) * vmax)
    end
end

"""
Fraction of samples in the G sector with the error from independent replicas. Only `measure!`
runs, so the sector weight keeps the value it was built with. `build(r)` builds replica r.
"""
function g_fraction(build, moves; replicas = 24, samples = 40_000)
    means = map(1:replicas) do r
        s = build(r)
        mv = moves()
        measure!(s, mv, (); steps = 20_000)
        count = 0
        for _ in 1:samples
            measure!(s, mv, (); steps = 5)
            count += sector(s) == Sector.G
        end
        count / samples
    end
    μ, σ = replica_estimates(reshape(means, :, 1))
    return only(μ), only(σ)
end

# One-body density matrix between regions (RegionDensityMatrix, docs/derivations.md §12.7).
# For ideal bosons G_M(x, y; τ) = Σ_k ρ_{kM-1}(x, y) Z_{N-k}/Z_N, with ρ_ℓ the open chain of ℓ
# links between fixed ends, e^{-τV(x)} ⟨x| (e^{-τK} e^{-τV})^ℓ |y⟩. With a potential that is a
# sum over the coordinates and regions that are products of regions of one coordinate (the
# cells of a grid), the matrix element between regions is the product over the coordinates of
# the projections of the one-coordinate chain, so the matrix is a Kronecker power.

"""
Indicator functions of the regions of one coordinate on the grid `x` of midpoints of spacing
`dx`, normalised to unit norm on the grid: column a is 1_{A_a}(x_i)/√|A_a|, with |A_a| the grid
length of the region. `member(xi, a)` says whether midpoint `xi` lies in region a of `K`.
"""
function region_projector(member, x, dx, K)
    U = [member(xi, a) ? 1.0 : 0.0 for xi in x, a in 1:K]
    return U ./ sqrt.(dx .* sum(U; dims = 1))
end

"""
The cells of `nbins` per coordinate on [-L/2, L/2), as `region_projector` regions: midpoint
xi lies in cell a when a = ⌊(xi + L/2)/(L/nbins)⌋ + 1.
"""
cell_member(L, nbins) = (xi, a) -> floor(Int, (xi + L / 2) / (L / nbins)) + 1 == a

"""
One-body density matrix per particle ρ_kl/N of `N` ideal bosons (λ given) in `d` dimensions
between the regions of `projector(x, dx)` along each coordinate, on the ring [-L/2, L/2) with
the potential `V` of one coordinate, at the time step τ = β/M: Σ_k Z_{N-k}/Z_N times the d-th
Kronecker power of Uᵀ ρ_{kM-1} U, over N. The chains come from the transfer matrix of
`coordinate_chains` on `n` midpoints, whose boundaries should hold those of the regions.
"""
function region_matrix_reference(V, β, M, L, λ, N, d, projector; n = 240, images = 6)
    τ = β / M
    dx = L / n
    x = [-L / 2 + (i - 0.5) * dx for i in 1:n]
    e = exp.(-τ .* V.(x))
    ρ(u) = sum(exp(-(u + m * L)^2 / (4 * λ * τ)) for m in (-images):images) / sqrt(4π * λ * τ)
    T = [ρ(x[i] - x[j]) * e[j] * dx for i in 1:n, j in 1:n]
    U = projector(x, dx)
    powers = [T]
    for ℓ in 2:(N * M)
        push!(powers, powers[end] * T)
    end
    Z = canonical_partition_functions(k -> tr(powers[k * M])^d, N)
    return sum(1:N) do k
        B = U' * ((dx .* e) .* powers[k * M - 1]) * U
        Z[N - k + 1] / Z[N + 1] .* reduce(kron, fill(B, d)) ./ N
    end
end

"""
Chin-action chains of one coordinate on the ring [-L/2, L/2) with potential `V` and derivative
`dV`, for alternating odd/even slices with parameter `α`, by the transfer matrices on `n`
midpoints for ℓ = 1..`links`:
- `closed[ℓ]` = Tr[(T₂ T₁)^{ℓ/2}] (defined for even ℓ);
- `open_odd[ℓ]`, `open_even[ℓ]`: open chain weights starting at an odd or even tail slice;
- `cosine_odd[ℓ, q]`, `cosine_even[ℓ, q]`: Fourier moments ⟨cos(2πq(h - t)/L)⟩ for each tail parity.
"""
function chin_coordinate_chains(V, dV, τ, L, λ, links, α; n = 240, images = 6, harmonics = 2)
    dx = L / n
    x = [-L / 2 + (i - 0.5) * dx for i in 1:n]
    (c₁, d₁), (c₂, d₂) = PathIntegralMonteCarlo.slice_weights(Chin(; α), 1), PathIntegralMonteCarlo.slice_weights(Chin(; α), 2)
    e1 = [exp(-τ * (c₁ * V(xi) + d₁ * τ^2 * λ * dV(xi)^2)) for xi in x]
    e2 = [exp(-τ * (c₂ * V(xi) + d₂ * τ^2 * λ * dV(xi)^2)) for xi in x]
    ρ(u) = sum(exp(-(u + m * L)^2 / (4 * λ * τ)) for m in (-images):images) / sqrt(4π * λ * τ)
    K = [ρ(x[i] - x[j]) * dx for i in 1:n, j in 1:n]
    T1 = K .* e1'
    T2 = K .* e2'
    ends1 = [dx * e1[i] for i in 1:n, j in 1:n]
    ends2 = [dx * e2[i] for i in 1:n, j in 1:n]
    mom1 = [dx * e1[i] * cos(2π * q / L * (x[i] - x[j])) for i in 1:n, j in 1:n, q in 1:harmonics]
    mom2 = [dx * e2[i] * cos(2π * q / L * (x[i] - x[j])) for i in 1:n, j in 1:n, q in 1:harmonics]
    closed = zeros(links)
    open_odd, open_even = zeros(links), zeros(links)
    cos_odd, cos_even = zeros(links, harmonics), zeros(links, harmonics)
    P_odd, P_even = copy(T1), copy(T2)
    for ℓ in 1:links
        if ℓ > 1
            P_odd = (iseven(ℓ) ? T2 : T1) * P_odd
            P_even = (iseven(ℓ) ? T1 : T2) * P_even
        end
        iseven(ℓ) && (closed[ℓ] = tr(P_odd))
        e_head_odd = iseven(ℓ) ? ends1 : ends2
        e_head_even = iseven(ℓ) ? ends2 : ends1
        m_head_odd = iseven(ℓ) ? mom1 : mom2
        m_head_even = iseven(ℓ) ? mom2 : mom1
        open_odd[ℓ] = dot(e_head_odd, P_odd)
        open_even[ℓ] = dot(e_head_even, P_even)
        for q in 1:harmonics
            cos_odd[ℓ, q] = dot(view(m_head_odd, :, :, q), P_odd) / open_odd[ℓ]
            cos_even[ℓ, q] = dot(view(m_head_even, :, :, q), P_even) / open_even[ℓ]
        end
    end
    return closed, open_odd, open_even, cos_odd, cos_even
end

function chin_ring_trap_sector_probability(β, M, L, d, N, α; n = 240, kwargs...)
    τ = β / M
    closed, open_odd, open_even, _, _ = chin_coordinate_chains(x -> x^2 / 2, x -> x, τ, L, 0.5, N * M, α; n)
    open_d(ℓ) = 0.5 * (open_odd[ℓ]^d + open_even[ℓ]^d)
    return sector_probability(k -> closed[k * M]^d, open_d, N; λ = 0.5, τ, d, M, kwargs...)
end

function chin_ring_trap_head_tail(β, M, L, d, N, α; mbar, n = 240, harmonics = 2)
    τ = β / M
    closed, open_odd, open_even, cos_odd, cos_even = chin_coordinate_chains(x -> x^2 / 2, x -> x, τ, L, 0.5, N * M, α; n, harmonics)
    open_d(ℓ) = 0.5 * (open_odd[ℓ]^d + open_even[ℓ]^d)
    cos_d(ℓ, q) = (open_odd[ℓ]^d * cos_odd[ℓ, q] + open_even[ℓ]^d * cos_even[ℓ, q]) / (open_odd[ℓ]^d + open_even[ℓ]^d)
    return head_tail_reference(k -> closed[k * M]^d, open_d, cos_d, N; mbar, M, harmonics)
end

"""Exact finite-M Green's function G(k, gτ) on the ring trap under Chin(; α) for shells |n| ≤ nmax."""
function chin_ring_trap_greens_function(β, M, L, d, N, α; mbar, nmax = 2, n = 240)
    τ = β / M
    harmonics = max(1, nmax)
    closed, open_odd, open_even, cos_odd, cos_even = chin_coordinate_chains(x -> x^2 / 2, x -> x, τ, L, 0.5, N * M, α; n, harmonics)
    Z = canonical_partition_functions(k -> closed[k * M]^d, N)
    side = 2nmax + 1
    vecs = [ [mod(div(idx, side^(a - 1)), side) - nmax for a in 1:d] for idx in 0:(side^d - 1) ]
    vecs = [v for v in vecs if sum(abs2, v) <= nmax^2]
    norms = sort!(unique!([sum(abs2, v) for v in vecs]))
    G = zeros(length(norms), mbar)
    cval(tbl, ℓ, m) = m == 0 ? 1.0 : tbl[ℓ, abs(m)]
    for (r, norm2) in enumerate(norms)
        shell = [v for v in vecs if sum(abs2, v) == norm2]
        for g in 1:mbar
            acc = 0.0
            for v in shell, k in 1:N
                ℓ = k * M - g
                odd_term = open_odd[ℓ]^d * prod(cval(cos_odd, ℓ, m) for m in v)
                even_term = open_even[ℓ]^d * prod(cval(cos_even, ℓ, m) for m in v)
                acc += 0.5 * (odd_term + even_term) * Z[N - k + 1] / Z[N + 1]
            end
            G[r, g] = acc / (length(shell) * L^d)
        end
    end
    return G
end
