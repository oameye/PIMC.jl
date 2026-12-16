# Exact finite-M density imaginary-time correlation function F(q, t) and static structure
# factor S(q) = F(q, 0) for ideal bosons on a d-dimensional periodic torus of side L
# (docs/derivations.md §31, §32).

# Exact 1D free-particle partition function and density ITCF on a ring of side L at inverse
# temperature β_eff and imaginary time s ∈ [0, β_eff]. Both terms in the exponent are ≤ 0.
function exact_free_1d_Z(β_eff::Float64, L::Float64, λ::Float64; ncut::Int = 30)
    c = (2π / L)^2 * λ
    return sum(exp(-β_eff * c * n^2) for n in (-ncut):ncut)
end

function exact_free_1d_F(m::Int, s::Float64, β_eff::Float64, L::Float64, λ::Float64; ncut::Int = 30)
    c = (2π / L)^2 * λ
    num = sum(exp(-(β_eff - s) * c * n^2 - s * c * (n + m)^2) for n in (-ncut):ncut)
    den = sum(exp(-β_eff * c * n^2) for n in (-ncut):ncut)
    return num / den
end

function exact_free_d_F(nvec::NTuple{D, Int}, s::Float64, β_eff::Float64, L::Float64, λ::Float64) where {D}
    val = 1.0
    for a in 1:D
        val *= exact_free_1d_F(nvec[a], s, β_eff, L, λ)
    end
    return val
end

# Canonical partition functions Z_0..Z_N of ideal bosons on a d-torus via Landsberg recursion.
function ideal_boson_Z(N::Int, β::Float64, L::Float64, λ::Float64, d::Int)
    Z = ones(Float64, N + 1) # Z[n + 1] = Z_n(β)
    Z1 = [exact_free_1d_Z(ℓ * β, L, λ)^d for ℓ in 1:N]
    for n in 1:N
        Z[n + 1] = sum(Z1[ℓ] * Z[n - ℓ + 1] for ℓ in 1:n) / n
    end
    return Z, Z1
end

# Exact finite-M canonical ideal-boson density ITCF F_N(q, t) for integer wavevector nvec.
function exact_canonical_boson_F(nvec::NTuple{D, Int}, t::Float64, N::Int, β::Float64, L::Float64, λ::Float64) where {D}
    all(iszero, nvec) && return Float64(N)
    Z, Z1 = ideal_boson_Z(N, β, L, λ, D)
    total = 0.0
    for ℓ in 1:N
        cycle_sum = 0.0
        for r in 0:(ℓ - 1)
            cycle_sum += exact_free_d_F(nvec, r * β + t, ℓ * β, L, λ)
        end
        total += Z[N - ℓ + 1] * Z1[ℓ] * cycle_sum
    end
    return total / (N * Z[N + 1])
end

# Exact finite-M truncated grand-canonical ideal-boson density ITCF F_{GC,C}(q, t).
function exact_grand_canonical_boson_F(
        nvec::NTuple{D, Int}, t::Float64, μ::Float64, capacity::Int, β::Float64, L::Float64, λ::Float64,
    ) where {D}
    Z, _ = ideal_boson_Z(capacity, β, L, λ, D)
    num, den = 0.0, 0.0
    for N in 1:capacity
        w = exp(β * μ * N) * Z[N + 1]
        num += w * N * exact_canonical_boson_F(nvec, t, N, β, L, λ)
        den += w * N
    end
    return num / den
end
