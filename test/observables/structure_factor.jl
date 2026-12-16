# Static structure factor S(q) = ⟨|ρ_q|²⟩/⟨N⟩ and its connected part S_c(q) of
# `StructureFactor` (docs/derivations.md §21) against exact finite-M values, each on every
# shell |n| ≤ nmax of a ring: one particle in a periodic well, whose density mode ⟨ρ_q⟩ the
# transfer matrix gives; ideal bosons, canonical and grand-canonical, whose free links are
# exact at any M; and a pair of hard points, whose exact pair propagator makes the slice
# distribution that of the continuum. Each reference is independent of the package.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "calibration.jl"))
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "transfer_matrix.jl"))
include(joinpath(@__DIR__, "..", "helpers", "cosine_lattice.jl"))
include(joinpath(@__DIR__, "..", "helpers", "hard_rods.jl"))

# Σₖ ⟨nₖ n_{k+j}⟩ of n ideal bosons on a ring of length L, j ≠ 0: the probability that the
# modes k and k + j hold at least m and m′ of the particles is
# xₖ^m x_{k+j}^m′ Z_{n-m-m′}/Z_n, with xₖ = e^{-βλ(2πk/L)²}, so that
# nₖ n_{k+j} = Σ_{m,m′≥1} 1[nₖ ≥ m] 1[n_{k+j} ≥ m′]. Then ⟨|ρ_q|²⟩ = n + Σₖ ⟨nₖ n_{k+j}⟩ for q = 2πj/L.
function mode_pairs(β, L, λ, Z, n, j; kmax = 30)
    x(k) = exp(-β * λ * (2π * k / L)^2)
    total = 0.0
    for k in (-kmax):kmax, m in 1:(n - 1), m′ in 1:(n - m)
        total += x(k)^m * x(k + j)^m′ * Z[n - m - m′ + 1] / Z[n + 1]
    end
    return total
end

"""Exact S(q_j) and S_c(q_j) = S(q_j) (the mode ⟨ρ_q⟩ vanishes) of `n` ideal bosons, j = 0..jmax."""
function free_ring_structure_factor(β, L, λ, n, jmax)
    Z = canonical_partition_functions(k -> free_cycle(k, β, L, λ).z, n)
    return [j == 0 ? Float64(n) : 1 + mode_pairs(β, L, λ, Z, n, j) / n for j in 0:jmax]
end

# 4σ is the tolerance of `agrees`; every value compared is a mean over blocks of a chain much
# longer than its autocorrelation time.
function compare_shells(S, exact, exact_connected)
    d = distribution(S)
    @test length(d.mean) == length(exact)
    # the shell q = 0 of a canonical ensemble has no error and is compared apart
    @test count(>(1.0e-10), d.error) >= length(exact) - 1
    @test all(agrees((d.mean[i], d.error[i]), exact[i]) for i in eachindex(exact) if d.error[i] > 1.0e-10)
    @test all(agrees((d.connected[i], d.connected_error[i]), exact_connected[i]) for i in eachindex(exact) if d.connected_error[i] > 1.0e-10)
    return d
end

@testset "One particle in a periodic well: S = 1, S_c = 1 - |⟨ρ_q⟩|²" begin
    β, M, L, λ, depth, period, nmax = 1.0, 8, 4.0, 0.5, 15.0, 1.0, 6
    s = System(CosineLattice(depth, period); N = 1, M, β, L, λ, dim = 1, seed = 901)
    moves = (Displace(0.3), Reshape(4))
    S = StructureFactor(s; nmax)
    thermalise!(s, moves; steps = 20_000)
    measure!(s, moves, (S,); steps = 1_000_000, every = 5)
    r = transfer_matrix(x -> PathIntegralMonteCarlo.potential(CosineLattice(depth, period), x), L, λ, β / M, M; n = 120, dim = 1)
    mode(j) = abs(sum(r.density .* cis.(2π * j * r.axis / L)) * step(r.axis))
    exact_connected = [1 - mode(j)^2 for j in 0:nmax]
    d = distribution(S)
    @info "one particle in a periodic well" mean = d.mean connected = d.connected exact_connected
    @test sample_count(S) == 200_000
    @test all(≈(1; atol = 1.0e-9), d.mean)
    # the well has period L/4, so ⟨ρ_q⟩ is large at |n| = 4 and small at the others
    @test exact_connected[5] < 0.75 < minimum(exact_connected[[2, 3, 4, 6, 7]])
    @test all(agrees((d.connected[j + 1], d.connected_error[j + 1]), exact_connected[j + 1]) for j in 0:nmax if d.connected_error[j + 1] > 0)
    # S and S_c differ at |n| = 4, where a structure factor without the mode would be wrong
    @test !agrees((d.connected[5], d.connected_error[5]), 1.0; nσ = 6)
end

@testset "Ideal bosons on a ring, canonical, N = $N" for (N, seed) in ((2, 902), (3, 903))
    β, M, L, λ, nmax = 1.0, 4, 2.5, 0.5, 4
    s = System(NoPotential(); N, M, β, L, λ, dim = 1, seed)
    moves = (Displace(1.0), Reshape(2), Permute(2))
    S = StructureFactor(s; nmax)
    thermalise!(s, moves; steps = 20_000)
    measure!(s, moves, (S,); steps = 2_000_000, every = 5)
    exact = free_ring_structure_factor(β, L, λ, N, nmax)
    d = compare_shells(S, exact, exact)
    @info "ideal bosons on a ring, N = $N" mean = d.mean exact error = d.error
    @test d.mean[1] ≈ N
    @test d.connected[1] ≈ 0 atol = 1.0e-9
    # distinguishable particles have S = 1 at q ≠ 0: the first shell is 40 errors away, and the
    # shells beyond are not distinguishable from it (0 to 1.5 errors)
    @test !agrees((d.mean[2], d.error[2]), 1.0; nσ = 6)
end

@testset "Ideal bosons on a ring, grand-canonical, μ = $μ" for (μ, seed) in ((0.0, 904), (-1.0, 905))
    β, M, L, λ, capacity, nmax = 1.0, 4, 2.5, 0.5, 4, 3
    s = System(NoPotential(); N = 1, M, β, L, λ, dim = 1, seed, ensemble = GrandCanonical(μ; capacity))
    moves = (OpenClose(M - 1; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))
    S = StructureFactor(s; nmax)
    thermalise!(s, moves; steps = 20_000)
    measure!(s, moves, (S,); steps = 12_000_000, every = 5)
    Z = canonical_partition_functions(k -> free_cycle(k, β, L, λ).z, capacity)
    P = grand_canonical_weights(Z, β, μ)
    N = sum(n * P[n + 1] for n in 0:capacity)
    # ratio of averages: ⟨|ρ_q|²⟩ = Σₙ P(n) (n + Σₖ ⟨nₖ n_{k+j}⟩ₙ), ⟨ρ_q⟩ = 0 for q ≠ 0, and ⟨ρ_0⟩ = N
    pairs(j) = sum(P[n + 1] * (n + (j == 0 ? n * (n - 1) : mode_pairs(β, L, λ, Z, n, j))) for n in 0:capacity)
    exact = [pairs(j) / N for j in 0:nmax]
    exact_connected = [j == 0 ? (sum(P[n + 1] * n^2 for n in 0:capacity) - N^2) / N : exact[j + 1] for j in 0:nmax]
    # the average of per-sample ratios |ρ_q|²/N over the samples with N > 0
    per_sample = [sum(P[n + 1] * (n + (j == 0 ? n * (n - 1) : mode_pairs(β, L, λ, Z, n, j))) / n for n in 1:capacity) / (1 - P[1]) for j in 0:nmax]
    d = compare_shells(S, exact, exact_connected)
    @info "ideal bosons on a ring, grand-canonical, μ = $μ" mean = d.mean exact error = d.error connected = d.connected exact_connected per_sample
    # The per-sample ratio differs from the ratio of averages by 50 to 100 errors at q = 0 and by
    # 8 to 10 at the first shell with these steps (4.7 at 3·10⁶ steps); at the shells beyond, S
    # hardly depends on N and no step count of this size separates them.
    @test !agrees((d.mean[1], d.error[1]), per_sample[1]; nσ = 6)
    @test !agrees((d.mean[2], d.error[2]), per_sample[2]; nσ = 6)
end

# The relative coordinate x = x₁ - x₂ ∈ (0, L) of two hard points has the states sin(πjx/L)
# with the centre-of-mass momenta K = 2πn/L, n + j + 1 even for bosons and every n for
# distinguishable particles (test/helpers/hard_rods.jl). |ρ_q|² = 2 + 2cos(qx) and
# ⟨cos(2πmx/L)⟩ = -δ_{jm}/2 in the state j, so S(q_m) = 1 - P(j = m)/2. The points exchange
# without crossing, both advancing by about L/2, which the moves of `canonical_moves` include
# through `Permute`; without it the chain samples the distinguishable statistics. At β = 1 on a
# ring of 3 the two references differ by 0.006 at the first two shells, 10 errors at the steps
# below.
@testset "Tonks pair on a ring, bosons" begin
    β, M, L, λ, nmax = 1.0, 8, 3.0, 0.5, 4
    weight(j, parity) = sum(exp(-β * λ * ((2π * n / L)^2 / 2 + 2 * (π * j / L)^2)) for n in -60:60 if parity(n, j))
    reference(parity) = begin
        Z = sum(weight(j, parity) for j in 1:60)
        [j == 0 ? 2.0 : 1 - weight(j, parity) / (2Z) for j in 0:nmax]
    end
    bosons, distinguishable = reference((n, j) -> iseven(n + j + 1)), reference((n, j) -> true)
    @test sum(weight(j, (n, j) -> iseven(n + j + 1)) for j in 1:60) ≈ hard_rod_pair(0.0, β, L; λ).Z
    s = System(NoPotential(), HardRodInteraction(0); N = 2, M, β, L, λ, dim = 1, seed = 906, initial_extent = 0.5)
    moves = canonical_moves(s)
    S = StructureFactor(s; nmax)
    thermalise!(s, moves; steps = 20_000)
    measure!(s, moves, (S,); steps = 12_000_000, every = 5)
    d = compare_shells(S, bosons, bosons)
    @info "Tonks pair on a ring" mean = d.mean bosons distinguishable error = d.error
    @test all(!agrees((d.mean[i], d.error[i]), distinguishable[i]; nσ = 6) for i in 2:3)
    # and free bosons, which also exchange but cross
    free = free_ring_structure_factor(β, L, λ, 2, 1)
    @test !agrees((d.mean[2], d.error[2]), free[2]; nσ = 6)
end
