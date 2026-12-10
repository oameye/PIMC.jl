# Exact references for one-dimensional hard rods of length a on a ring, none of which
# evaluates the package's pair action.

"""
    hard_rod_ring_energy(N, a, β, L; λ = 0.5, window) -> Float64

Exact energy of `N` bosonic hard rods of length `a` on a ring of length `L` with
H = -λ Σ ∂², from the Bethe ansatz of the Tonks mapping. In the coordinates
yᵢ = xᵢ - (i - 1) a of the ordered rods the wavefunction is a Slater determinant of plane
waves e^{ikⱼy}, hard points on the reduced length L′ = L - N a. Taking x₁ round the ring
relabels the rods cyclically and shifts every y by a, so the periodicity condition is
e^{ikⱼL′} = (-1)^(N-1) e^{-iKa} with K = Σkⱼ: kⱼ L′ = 2π Iⱼ - K a with distinct Iⱼ, integer
for odd N and half-integer for even N, and summing it gives K = 2π ΣIⱼ/L. The energy is
λ Σ kⱼ². At a = 0 these are free fermions on L; for a > 0 the twist K a makes the spectrum
differ from that of hard points on L′. The states are enumerated with every |Iⱼ| ≤ `window`.
"""
function hard_rod_ring_energy(N, a, β, L; λ = 0.5, window)
    φ = iseven(N) ? 0.5 : 0.0
    L′ = L - N * a
    Is = [m + φ for m in (-window):window if abs(m + φ) <= window]
    Z, S = 0.0, 0.0
    chosen = Float64[]
    function visit(start)
        if length(chosen) == N
            K = 2π * sum(chosen) / L
            E = λ * sum(((2π * I - K * a) / L′)^2 for I in chosen)
            w = exp(-β * E)
            Z += w
            S += E * w
            return
        end
        for i in start:length(Is)
            push!(chosen, Is[i])
            visit(i + 1)
            pop!(chosen)
        end
        return
    end
    visit(1)
    return S / Z
end

"""
    hard_rod_pair(a, β, L; λ = 0.5) -> (; Z, energy)

Exact partition function Z = Tr e^{-βH} and energy of two bosonic hard rods of length `a` on a ring of length `L`, from the centre
of mass X and the relative coordinate x = x₁ - x₂ ∈ (a, L - a): Ψ = e^{iKX} sin(q(x - a))
with nodes at both faces of the core, q(L - 2a) = πj, j ≥ 1. Taking x₁ round the ring maps
X → X + L/2 and x → x + L, and the bosonic symmetry x → -x then requires e^{iKL/2} = (-1)^(j+1):
K = 2πn/L with n of the parity of j + 1. E = λ(K²/2 + 2q²). The sums stop where
e^{-βE} < 10⁻²⁰.
"""
function hard_rod_pair(a, β, L; λ = 0.5)
    Emax = 46 / β
    Z, S = 0.0, 0.0
    jmax = ceil(Int, sqrt(Emax / (2λ)) * (L - 2a) / π) + 1
    nmax = ceil(Int, sqrt(2Emax / λ) * L / (2π)) + 1
    for j in 1:jmax, n in (-nmax):nmax
        isodd(n + j + 1) && continue
        q, K = π * j / (L - 2a), 2π * n / L
        E = λ * (K^2 / 2 + 2q^2)
        w = exp(-β * E)
        Z += w
        S += E * w
    end
    return (; Z, energy = S / Z)
end

"""Exact probability of a two-hard-rod exchange on a ring, from the boson and fermion traces."""
function hard_rod_pair_exchange(a, β, L; λ = 0.5)
    Emax = 46 / β
    bosons, fermions = 0.0, 0.0
    jmax = ceil(Int, sqrt(Emax / (2λ)) * (L - 2a) / π) + 1
    nmax = ceil(Int, sqrt(2Emax / λ) * L / (2π)) + 1
    for j in 1:jmax, n in (-nmax):nmax
        q, K = π * j / (L - 2a), 2π * n / L
        weight = exp(-β * λ * (K^2 / 2 + 2q^2))
        if isodd(n + j + 1)
            fermions += weight
        else
            bosons += weight
        end
    end
    return (bosons - fermions) / (bosons + fermions)
end
