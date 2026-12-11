# Exact references for the one-dimensional contact interaction g δ(x₁ - x₂), none of which
# evaluates the package's closed form. `trapped_pair` uses `relative_chain` of references.jl,
# which the including file loads.
#
# The relative coordinate x = x₁ - x₂ of two particles with kinetic scale λ diffuses with
# constant D = 2λ, so its Hamiltonian is H = -D ∂² + g δ(x), with κ = g/(2D) = g/(4λ) the
# inverse length of the δ: the derivative jumps by 2κ ψ(0) across contact.
using LinearAlgebra: tr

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
    trapped_pair(g, β, M; n, X, bosons) -> (; energy, exchange)

Exact finite-M energy and exchange probability of two particles in `HarmonicTrap(1.0)` with
λ = 1/2, in one dimension, for the pair-product action with the exact relative propagator
and the primitive trap action. V(x₁) + V(x₂) = X² + x²/4 with X the centre of mass, and the
product of the two free links is the product of a centre-of-mass link (λ/2) and a relative
link (2λ), so the weight factorises (`relative_chain` in references.jl). The relative chain
has the transfer matrix K(x, x′) = e^{-τx²/8} ρ(x, x′; τ) e^{-τx′²/8} with ρ from
`line_propagator`, on `n` points of [-X, X].
"""
function trapped_pair(g, β, M; n, X, bosons::Bool)
    λ = 0.5
    function kernel(τ, x)
        σ = 2λ * τ
        return step(x) .* exp.(-τ .* x .^ 2 ./ 8) .* line_propagator(g, λ, σ, x, x; Λ = X + 12 * sqrt(σ)) .* exp.(-τ .* x' .^ 2 ./ 8)
    end
    return relative_chain(kernel, β, M; n, X, bosons)
end

"""
    trapped_hard_rod_pair(a, β, M; n, X) -> (; energy, exchange)

Exact finite-M energy of two hard rods of length `a` in `HarmonicTrap(1.0)`, for λ = 1/2,
from the relative transfer matrix on the ordered half-line x ≥ a. The kernel is the free
relative propagator minus its image in the hard-rod face. Exchange is zero because the two
ordering sectors do not connect.
"""
function trapped_hard_rod_pair(a, β, M; n, X)
    λ = 0.5
    τ = β / M
    ϵ = 1.0e-4 * τ
    function relative_lnz(t, intervals)
        x = range(a, X; length = intervals + 1)
        dx = step(x)
        weights = fill(dx, length(x))
        weights[begin] /= 2
        weights[end] /= 2
        σ = 2λ * t
        K = zeros(length(x), length(x))
        for j in eachindex(x), i in eachindex(x)
            ρ = free_line_propagator(σ, x[i], x[j]) - free_line_propagator(σ, x[i], 2a - x[j])
            K[i, j] = sqrt(weights[i] * weights[j]) * exp(-t * (x[i]^2 + x[j]^2) / 8) * ρ
        end
        return log(tr(K^M))
    end
    function at(intervals)
        relative_energy = -(relative_lnz(τ + ϵ, intervals) - relative_lnz(τ - ϵ, intervals)) / (2ϵ * M)
        return relative_energy + mode_energy(periodic(M), τ, 1.0, M)
    end
    return (; energy = richardson(at(2n), at(n)), exchange = 0.0)
end

"""
    ring_pair(g, β, L; λ = 0.5) -> (; Z, energy)

Exact partition function Z = Tr e^{-βH} and energy of two bosons on a ring of length `L` with H = -λ Σ ∂² + g δ(x₁ - x₂), from the
Bethe ansatz. With c = g/(2λ), total momentum K = 2πn/L and relative momentum k > 0,
kL - 2 atan(c/(2k)) = πj for every j ≥ 0 of the parity of n, and E = λ(K²/2 + 2k²). At
g = Inf this is kL = π(j + 1), two free fermions with antiperiodic momenta (Bose-Fermi
mapping). Each level is found by bisection; the sums stop where e^{-βE} < 10⁻²⁰.
"""
function ring_pair(g, β, L; λ = 0.5)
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
    return (; Z, energy = S / Z)
end
