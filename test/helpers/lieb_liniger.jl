# Exact references for the one-dimensional contact interaction g δ(x₁ - x₂), none of which
# evaluates the package's closed form.
#
# The relative coordinate x = x₁ - x₂ of two particles with kinetic scale λ diffuses with
# constant D = 2λ, so its Hamiltonian is H = -D ∂² + g δ(x), with κ = g/(2D) = g/(4λ) the
# inverse length of the δ: the derivative jumps by 2κ ψ(0) across contact.
using LinearAlgebra: dot, kron
include(joinpath(@__DIR__, "torus_links.jl"))

"""
    line_propagator(g, λ, σ, xs, ys; Λ) -> Matrix

ρ(x, y; τ) of the relative coordinate with σ = 2λτ for every x in `xs` and y in `ys`, from
the eigenstates of H in the box [-Λ, Λ] with walls: odd states sin(kx), k = nπ/Λ, and even
states cos(k|x| + θ) with tan θ = -κ/k (θ = -π/2 for g = Inf), kΛ + θ = (n + 1/2)π,
normalised by Λ - sin(2θ)/(2k). The walls change ρ by less than exp(-(Λ - |x|)(Λ - |y|)/σ),
and the sum stops where e^{-σk²} < 10⁻²⁰.
"""
function line_propagator(g, λ, σ, xs, ys; Λ)
    κ = g / (4λ)
    θ(k) = isinf(κ) ? -π / 2 : -atan(κ / k)
    nmax = ceil(Int, sqrt(46 / σ) * Λ / π) + 2
    odd = [n * π / Λ for n in 1:nmax]
    even = map(0:nmax) do n
        lo, hi = (n + 0.5) * π / Λ, (n + 1) * π / Λ   # kΛ = (n + 1/2)π - θ, θ ∈ [-π/2, 0)
        for _ in 1:200
            mid = (lo + hi) / 2
            mid * Λ + θ(mid) < (n + 0.5) * π ? (lo = mid) : (hi = mid)
        end
        (lo + hi) / 2
    end
    so(x) = [sin(k * x) * exp(-σ * k^2 / 2) / sqrt(Λ) for k in odd]
    se(x) = [cos(k * abs(x) + θ(k)) * exp(-σ * k^2 / 2) / sqrt(Λ - sin(2θ(k)) / (2k)) for k in even]
    A = reduce(hcat, [vcat(so(x), se(x)) for x in xs])
    B = reduce(hcat, [vcat(so(y), se(y)) for y in ys])
    return transpose(A) * B
end

"""Free relative propagator, diffusion constant 2λ: exp(-(x - x′)²/(4σ))/√(4πσ)."""
free_line_propagator(σ, x, x′) = exp(-(x - x′)^2 / (4σ)) / sqrt(4π * σ)

"""
    trapped_pair(g, β, M; λ = 0.5, n, X, bosons) -> (; energy, exchange)

Exact finite-M energy and exchange probability of two particles in `HarmonicTrap(1.0)` with
λ = 1/2, in one dimension, for the pair-product action with the exact relative propagator
and the primitive trap action. V(x₁) + V(x₂) = X² + x²/4 with X the centre of mass, and the
product of the two free links is the product of a centre-of-mass link (λ/2) and a relative
link (2λ), so the weight factorises. The centre of mass is a ring polymer of frequency 1
(`mode_energy` in references.jl). The relative chain has the transfer matrix
K(x, x′) = e^{-τx²/8} ρ(x, x′; τ) e^{-τx′²/8} with ρ from `line_propagator`, and the exchange
closes it onto -x: Z = Tr K^M + Tr(P K^M). The energy is -∂ ln Z/∂β at fixed M, by a central
difference in τ. The relative grid has `n` points on [-X, X], with contact on a node; the
kernel has a kink there, so the grid sums are extrapolated in h² from n and 2n - 1 points.
"""
function trapped_pair(g, β, M; λ = 0.5, n, X, bosons::Bool)
    lnz(τ, m) = relative_lnz(g, λ, τ, M, m, X, bosons)
    τ, ϵ = β / M, 1.0e-4 * β / M
    function at(m)
        Zs = lnz(τ, m)
        relative = -(lnz(τ + ϵ, m).total - lnz(τ - ϵ, m).total) / (2ϵ * M)
        return (; energy = relative, exchange = Zs.exchange)
    end
    coarse, fine = at(n), at(2n - 1)
    rel = map((a, b) -> (4b - a) / 3, coarse, fine)
    return (; energy = rel.energy + mode_energy(periodic(M), τ, 1.0, M), exchange = rel.exchange)
end

function relative_lnz(g, λ, τ, M, n, X, bosons)
    isodd(n) || throw(ArgumentError("n must be odd, so that contact is a grid point"))
    x = range(-X, X; length = n)
    h = step(x)
    σ = 2λ * τ
    Λ = X + 12 * sqrt(σ)
    K = h .* exp.(-τ .* x .^ 2 ./ 8) .* line_propagator(g, λ, σ, x, x; Λ) .* exp.(-τ .* x' .^ 2 ./ 8)
    P = K^M
    Z1 = sum(P[i, i] for i in 1:n)
    Zx = bosons ? sum(P[i, n + 1 - i] for i in 1:n) : 0.0
    return (; total = log(Z1 + Zx), exchange = Zx / (Z1 + Zx))
end

"""
    ring_pair_energy(g, β, L; λ = 0.5) -> Float64

Exact energy of two bosons on a ring of length `L` with H = -λ Σ ∂² + g δ(x₁ - x₂), from the
Bethe ansatz. With c = g/(2λ), total momentum K = 2πn/L and relative momentum k > 0,
kL - 2 atan(c/(2k)) = πj for every j ≥ 0 of the parity of n, and E = λ(K²/2 + 2k²). At
g = Inf this is kL = π(j + 1), two free fermions with antiperiodic momenta (Bose-Fermi
mapping). Each level is found by bisection; the sums stop where e^{-βE} < 10⁻²⁰.
"""
function ring_pair_energy(g, β, L; λ = 0.5)
    c = g / (2λ)
    Emax = 46 / β
    Z, S = 0.0, 0.0
    nmax = ceil(Int, sqrt(2Emax / λ) * L / (2π)) + 1
    for n in (-nmax):nmax
        K = 2π * n / L
        for j in (isodd(n) ? 1 : 0):2:typemax(Int)
            # φ(k) = kL - 2atan(c/2k) rises from -π to ∞, and kL ∈ (πj, πj + π] on its root
            lo, hi = π * j / L, π * (j + 1) / L
            for _ in 1:200
                mid = (lo + hi) / 2
                mid * L - 2atan(c / (2mid)) < π * j ? (lo = mid) : (hi = mid)
            end
            k = (lo + hi) / 2
            E = λ * (K^2 / 2 + 2k^2)
            λ * K^2 / 2 > Emax && break
            E > Emax && break
            w = exp(-β * E)
            Z += w
            S += E * w
        end
    end
    return S / Z
end

"""
    tonks_ring_energy(N, β, L; λ = 0.5) -> Float64

Exact energy of `N` hard-core bosons on a ring of length `L` (g = Inf), from the Bose-Fermi
mapping: `N` free fermions with periodic momenta for odd `N` and antiperiodic momenta for
even `N`, through the cycle recursion of `ideal_bosons` (references.jl) with the sign
(-1)^(k+1) of a fermion cycle of length k.
"""
function tonks_ring_energy(N, β, L; λ = 0.5)
    φ = iseven(N) ? 0.5 : 0.0
    ks = [2π * (m + φ) / L for m in -200:200]
    w(k) = sum(exp(-k * β * λ * q^2) for q in ks)
    z(k) = (-1)^(k + 1) * w(k)
    ε(k) = k * sum(λ * q^2 * exp(-k * β * λ * q^2) for q in ks) / w(k)
    return ideal_bosons(z, ε, N)[1]
end

"""
    tonks_pair_on_ring(β, M, L; λ = 0.5, n) -> energy

Exact finite-M energy of the sampled distribution of two hard-core bosons on a ring of
length `L`, also when links reach round the ring. The pair is one point (x₁, x₂) of the
torus; a time step carries the torus links of both particles (`link_matrices`, images
summed) and the hard-core factor of their relative link from r to r′, the minimum images of
x₁ - x₂ on its two slices, with the end farther from contact moved by L when r′ - r exceeds
L/2: 1 - exp(-r r′/σ) when r r′ > 0 and 0 when the link crosses contact. The geometry is written out here, not taken
from the package. For bosons the path may close onto the swapped point. The energy is
-Tr(S′T^{M-1}∂_τT)/Tr(S′T^M) with ∂_τ of the factor -exp(-a) a/τ, a = r r′/σ. The factor
has kinks along contact and jumps where the link is L/2 long, both on grid nodes (n even),
so the sums are extrapolated in h² from n and 3n/2 points.
"""
function tonks_pair_on_ring(β, M, L; λ = 0.5, n)
    iseven(n) || throw(ArgumentError("n must be even"))
    coarse, fine = tonks_pair_on_grid(β, M, L, λ, n), tonks_pair_on_grid(β, M, L, λ, 3n ÷ 2)
    return (9fine - 4coarse) / 5
end

function tonks_pair_on_grid(β, M, L, λ, n)
    τ = β / M
    σ = 2λ * τ
    x = grid_axis(L, n)
    k, dk = link_matrices(L, λ, τ, n)
    wrap(v) = v - L * round(v / L)
    rel = [wrap(a - b) for b in x for a in x]     # column-major: x₁ runs fastest
    F, dF = zeros(n^2, n^2), zeros(n^2, n^2)
    function factor(r, r′, wrapped)
        if wrapped                  # past the antipode: move the end farther from contact
            shift = copysign(L, r′ - r)
            abs(r) <= abs(r′) ? (r′ -= shift) : (r += shift)
        end
        r * r′ > 0 || return 0.0, 0.0
        a = r * r′ / σ
        return -expm1(-a), -exp(-a) * a / τ
    end
    for j in eachindex(rel), i in eachindex(rel)
        r, r′ = rel[i], rel[j]
        gap = abs(r′ - r) - L / 2
        if abs(gap) < 1.0e-9 * L
            # the weight jumps where the link is half the ring long, on a grid node: the
            # mean of its two sides keeps the sum second order in h
            f₋, d₋ = factor(r, r′, false)
            f₊, d₊ = factor(r, r′, true)
            F[i, j], dF[i, j] = (f₋ + f₊) / 2, (d₋ + d₊) / 2
        else
            F[i, j], dF[i, j] = factor(r, r′, gap > 0)
        end
    end
    K = kron(k, k)
    T = K .* F
    dT = (kron(dk, k) .+ kron(k, dk)) .* F .+ K .* dF
    P = T^(M - 1)
    swap = vec(permutedims(reshape(1:(n^2), n, n)))
    S = P[swap, :]
    return -(dot(P, dT) + dot(S, dT)) / (dot(P, T) + dot(S, T))
end
