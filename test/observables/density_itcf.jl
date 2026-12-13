# Density imaginary-time correlation function F(q, kτ) (DensityITCF, ADR 0113,
# docs/derivations.md §30): contract, zero-allocation observe!, exact finite-M validation
# against analytical formulas for 1D/2D/3D free Boltzmannons, canonical ideal bosons,
# grand-canonical ideal bosons (MomentumShells and MomentumGrid), f-sum rule, state I/O,
# and HostLoop vs KernelEx(CPU()) agreement on interacting 2D ContactInteraction bosons.
using KernelAbstractions: CPU
using PIMC, Test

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

# Shell-averaged exact value for MomentumShells up to nmax in D dimensions.
function exact_shells_matrix(f_vec, D::Int, nmax::Int, times)
    side = 2nmax + 1
    vecs = NTuple{D, Int}[]
    norm2s = Int[]
    for idx in 0:(side^D - 1)
        v = ntuple(a -> mod(div(idx, side^(a - 1)), side) - nmax, D)
        n2 = sum(abs2, v)
        if n2 <= nmax^2
            push!(vecs, v)
            push!(norm2s, n2)
        end
    end
    shells = sort!(unique(norm2s))
    out = zeros(Float64, length(shells), length(times))
    for (si, n2) in enumerate(shells)
        members = [v for (v, m2) in zip(vecs, norm2s) if m2 == n2]
        for (ti, t) in enumerate(times)
            out[si, ti] = sum(f_vec(v, t) for v in members) / length(members)
        end
    end
    return out
end

function exact_grid_matrix(f_vec, D::Int, nmax::Int, times)
    side = 2nmax + 1
    V = side^D
    out = zeros(Float64, V, length(times))
    for idx in 0:(V - 1)
        v = ntuple(a -> mod(div(idx, side^(a - 1)), side) - nmax, D)
        for (ti, t) in enumerate(times)
            out[idx + 1, ti] = f_vec(v, t)
        end
    end
    return out
end

@testset "DensityITCF contract, validation, zero allocations, and state I/O" begin
    s = System(NoPotential(); N = 3, M = 8, β = 1.0, L = 3.0, dim = 2, seed = 101)
    F_shells = DensityITCF(s; nmax = 2)
    F_grid = DensityITCF(s, MomentumGrid(); nmax = 1)
    F_zero = DensityITCF(s; nmax = 0)

    @test sample_count(F_shells) == 0
    @test_throws ArgumentError distribution(F_shells)
    @test_throws ArgumentError DensityITCF(s; nmax = -1)
    @test_throws ArgumentError DensityITCF(s; nmax = 50) # > largest_nmax(2) = 49

    # Mismatched system throws in measure! and observe!
    s_other_M = System(NoPotential(); N = 3, M = 6, β = 1.0, L = 3.0, dim = 2, seed = 102)
    s_other_L = System(NoPotential(); N = 3, M = 8, β = 1.0, L = 4.0, dim = 2, seed = 103)
    s_other_d = System(NoPotential(); N = 3, M = 8, β = 1.0, L = 3.0, dim = 3, seed = 104)
    moves = (Displace(0.5), Reshape(3))
    @test_throws ArgumentError measure!(s_other_M, moves, (F_shells,); steps = 10)
    @test_throws ArgumentError measure!(s_other_L, moves, (F_shells,); steps = 10)
    @test_throws ArgumentError measure!(s_other_d, moves, (F_shells,); steps = 10)
    @test_throws ArgumentError PIMC.observe!(F_shells, s_other_M)
    @test_throws ArgumentError PIMC.observe!(F_shells, s_other_d)

    # Zero-allocation observe! after warm-up
    PIMC.observe!(F_shells, s)
    PIMC.observe!(F_grid, s)
    PIMC.observe!(F_zero, s)
    @test (@allocated PIMC.observe!(F_shells, s)) == 0
    @test (@allocated PIMC.observe!(F_grid, s)) == 0
    @test (@allocated PIMC.observe!(F_zero, s)) == 0

    # Measure and inspect distribution shape, axes, covariance, and state I/O
    measure!(s, moves, (F_shells, F_grid, F_zero); steps = 500, every = 5)
    @test sample_count(F_shells) == 102 # 2 direct observe! + 100 from measure!
    d_shells = distribution(F_shells)
    q, t = d_shells.axis
    @test q ≈ [0.0, 2π / 3.0, 2π * sqrt(2) / 3.0, 4π / 3.0]
    @test collect(t) ≈ [0.0, 0.125, 0.25, 0.375, 0.5]
    @test size(d_shells.mean) == (4, 5)
    @test size(d_shells.error) == (4, 5)
    # q = 0 row is identically N = 3 in Canonical
    @test all(≈(3.0; atol = 1.0e-12), d_shells.mean[1, :])

    d_grid = distribution(F_grid)
    qg, tg = d_grid.axis
    @test qg ≈ [-2π / 3.0, 0.0, 2π / 3.0]
    @test size(d_grid.mean) == (9, 5)
    @test length(tg) == 5

    # Covariance API works
    cov = covariance(F_shells; points = [1, 2, 5])
    @test size(cov) == (3, 3)

    # State I/O round-trip preserves exact samples
    mktempdir() do dir
        path = joinpath(dir, "itcf_state.pimc")
        save_state(path, s, moves, (F_shells,))
        F_loaded = DensityITCF(s; nmax = 2)
        pool_state!((F_loaded,), path)
        @test sample_count(F_loaded) == sample_count(F_shells)
        @test distribution(F_loaded).mean == d_shells.mean
        @test distribution(F_loaded).error == d_shells.error
    end
end

@testset "Exact finite-M free Boltzmannons in $d dimensions" for (d, L, M, β, seed) in
    ((1, 2.5, 8, 1.0, 1001), (2, 2.5, 8, 1.0, 1002), (3, 2.5, 6, 1.0, 1003))
    λ = 0.5
    N = 2
    nmax = 1
    s0 = System(NoPotential(); N, M, β, L, λ, dim = d, seed)
    moves = (Displace(0.8), Reshape(max(2, M ÷ 2)))
    R = 8
    r = Replicas(s0, moves; count = R)
    thermalise!(r; steps = 5_000)
    F = DensityITCF(s0; nmax)
    measure!(r, (F,); steps = 40_000, every = 10)
    res = distribution(F)
    q_axis, t_axis = res.axis

    exact = exact_shells_matrix(
        (v, t) -> all(iszero, v) ? Float64(N) : exact_free_d_F(v, t, β, L, λ),
        d, nmax, t_axis,
    )
    # q = 0 row is exactly N
    @test all(≈(Float64(N); atol = 1.0e-12), res.mean[1, :])
    # q != 0, t = 0 is static structure factor S(q) = 1 for distinguishable free particles
    @test exact[2, 1] ≈ 1.0
    # Statistical match within 3.5 sigma across all nonzero-q points
    max_z = maximum(abs(res.mean[i, j] - exact[i, j]) / res.error[i, j] for i in 2:size(exact, 1), j in axes(exact, 2))
    @test max_z < 3.5

    # f-sum rule check: finite-difference slope -(F(q, τ) - F(q, 0)) / τ approaches λ q^2
    # Check against the exact finite-M slope from exact[2, :] (exact agreement within error)
    q1 = q_axis[2]
    τ = β / M
    mc_slope = -(res.mean[2, 2] - res.mean[2, 1]) / τ
    exact_slope = -(exact[2, 2] - exact[2, 1]) / τ
    @test exact_slope < λ * q1^2 # convexity of F(q, t) means finite-τ chord < continuum slope
    @test abs(mc_slope - exact_slope) < 4.0 * hypot(res.error[2, 2], res.error[2, 1]) / τ
end

@testset "Exact finite-M canonical ideal bosons in $d dimensions" for (d, N, M, β, L, seed) in
    ((1, 4, 8, 1.5, 4.0, 2001), (2, 4, 6, 1.5, 4.0, 2002), (3, 4, 6, 1.5, 3.5, 2003))
    λ = 0.5
    nmax = 1
    s0 = System(NoPotential(); N, M, β, L, λ, dim = d, seed)
    moves = (Displace(0.8), Reshape(max(2, M ÷ 2)), Permute(max(2, M ÷ 2)))
    R = 8
    r = Replicas(s0, moves; count = R)
    thermalise!(r; steps = 10_000)
    F_shells = DensityITCF(s0; nmax)
    F_grid = DensityITCF(s0, MomentumGrid(); nmax)
    measure!(r, (F_shells, F_grid); steps = 60_000, every = 10)

    res_s = distribution(F_shells)
    exact_s = exact_shells_matrix(
        (v, t) -> exact_canonical_boson_F(v, t, N, β, L, λ),
        d, nmax, res_s.axis[2],
    )
    # Bosonic bunching: F(q != 0, 0) = S(q) > 1
    @test exact_s[2, 1] > 1.05
    @test res_s.mean[2, 1] > 1.0
    max_z_s = maximum(abs(res_s.mean[i, j] - exact_s[i, j]) / res_s.error[i, j] for i in 2:size(exact_s, 1), j in axes(exact_s, 2))
    @test max_z_s < 3.5

    # MomentumGrid matches exact vector-by-vector values
    res_g = distribution(F_grid)
    exact_g = exact_grid_matrix(
        (v, t) -> exact_canonical_boson_F(v, t, N, β, L, λ),
        d, nmax, res_g.axis[2],
    )
    zero_row = (size(exact_g, 1) + 1) ÷ 2
    max_z_g = maximum(
        abs(res_g.mean[i, j] - exact_g[i, j]) / res_g.error[i, j]
            for i in axes(exact_g, 1), j in axes(exact_g, 2) if i != zero_row
    )
    @test max_z_g < 3.5
end

@testset "Exact finite-M GrandCanonical worm ideal bosons" begin
    d, M, β, L, λ = 2, 6, 1.0, 2.5, 0.5
    μ = -0.3
    cap = 8
    nmax = 1
    s0 = System(NoPotential(); N = 2, M, β, L, λ, dim = d, ensemble = GrandCanonical(μ; capacity = cap), seed = 3001)
    moves = (OpenClose(M - 1; sector_weight = 0.25), AdvanceRecede(2), Swap(2), Reshape(2), Displace(0.8))
    R = 8
    r = Replicas(s0, moves; count = R)
    thermalise!(r; steps = 15_000)
    F = DensityITCF(s0; nmax)
    measure!(r, (F,); steps = 80_000, every = 10)
    res = distribution(F)
    exact = exact_shells_matrix(
        (v, t) -> exact_grand_canonical_boson_F(v, t, μ, cap, β, L, λ),
        d, nmax, res.axis[2],
    )
    # Check both q = 0 (⟨N^2⟩/⟨N⟩) and q != 0 against exact truncated grand-canonical formula
    max_z = maximum(abs(res.mean[i, j] - exact[i, j]) / res.error[i, j] for i in axes(exact, 1), j in axes(exact, 2))
    @test max_z < 3.5
end

@testset "Interacting 2D ContactInteraction bosons: HostLoop vs KernelEx(CPU())" begin
    d, N, M, β, L, λ = 2, 4, 6, 1.0, 4.0, 0.5
    U = ContactInteraction(1.0; rmax = 1.5, ngrid = 32)
    R = 8

    # 1. Exact agreement on measure! from identical initial state
    s_h0 = System(NoPotential(), U; N, M, β, L, λ, dim = d, seed = 4001)
    r_h0 = Replicas(s_h0, (Displace(0.6), Reshape(3), Permute(3)); count = R)
    F_h0 = DensityITCF(s_h0; nmax = 1)
    measure!(r_h0, (F_h0,); steps = 500, every = 10, executor = KernelEx(PIMC.HostLoop()))

    s_k0 = System(NoPotential(), U; N, M, β, L, λ, dim = d, seed = 4001)
    r_k0 = Replicas(s_k0, (Displace(0.6), Reshape(3), Permute(3)); count = R)
    F_k0 = DensityITCF(s_k0; nmax = 1)
    measure!(r_k0, (F_k0,); steps = 500, every = 10, executor = KernelEx(CPU()))

    @test sample_count(F_h0) == sample_count(F_k0)
    @test distribution(F_h0).mean ≈ distribution(F_k0).mean rtol = 1.0e-12
    @test distribution(F_h0).error ≈ distribution(F_k0).error rtol = 1.0e-12

    # 2. Statistical agreement after thermalisation + longer measurement
    s_host = System(NoPotential(), U; N, M, β, L, λ, dim = d, seed = 4002)
    r_host = Replicas(s_host, (Displace(0.6), Reshape(3), Permute(3)); count = R)
    thermalise!(r_host; steps = 2_000, executor = KernelEx(PIMC.HostLoop()))
    F_host = DensityITCF(s_host; nmax = 1)
    measure!(r_host, (F_host,); steps = 10_000, every = 10, executor = KernelEx(PIMC.HostLoop()))

    s_kern = System(NoPotential(), U; N, M, β, L, λ, dim = d, seed = 4002)
    r_kern = Replicas(s_kern, (Displace(0.6), Reshape(3), Permute(3)); count = R)
    thermalise!(r_kern; steps = 2_000, executor = KernelEx(CPU()))
    F_kern = DensityITCF(s_kern; nmax = 1)
    measure!(r_kern, (F_kern,); steps = 10_000, every = 10, executor = KernelEx(CPU()))

    d_host = distribution(F_host)
    d_kern = distribution(F_kern)
    @test sample_count(F_host) == sample_count(F_kern)
    @test all(≈(Float64(N); atol = 1.0e-12), d_kern.mean[1, :])
    max_z = maximum(
        abs(d_host.mean[i, j] - d_kern.mean[i, j]) / hypot(d_host.error[i, j], d_kern.error[i, j])
            for i in 2:size(d_host.mean, 1), j in axes(d_host.mean, 2)
    )
    @test max_z < 3.5
end
