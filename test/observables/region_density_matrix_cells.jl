# One-body density matrix between cells (RegionDensityMatrix with `Cells`, docs/derivations.md
# §12.7): the matrix ρ_kl/⟨N⟩ in the basis of normalised indicator functions of the cells, and
# the Penrose-Onsager condensate fraction, its largest eigenvalue (natural_orbital), against
# their exact finite-M values for ideal bosons (test/helpers/worm_references.jl), in the
# canonical and the grand-canonical ensemble. Shells are tested in
# region_density_matrix_shells.jl.
#
# The systems are those of test/observables/greens_function.jl, on which Close is bounded
# (§12.5), so the spread of independent replicas is an error bar. Each replica also states the
# jackknife error of its fraction, whose calibration is tested against the exact value.
using PathIntegralMonteCarlo, Test
using LinearAlgebra: dot
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "worm_references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "region_matrix.jl"))

# Steps per replica. The Penrose-Onsager fraction of every system below lies 0.026 to 0.080 from
# the nearest wrong value, its quotient by the trace of the matrix (0.026 to 0.049) or G(τ)/N
# (0.046 to 0.080): at this length the replica error of the fraction is 0.0034 to 0.0043 in
# the trap and 0.0019 to 0.0043 elsewhere, which puts the wrong values 9 to 20 errors away.
const steps = 500_000

cells(L, nbins) = (x, dx) -> region_projector(cell_member(L, nbins), x, dx, nbins)
worm_set(mbar) = s -> (OpenClose(mbar; sector_weight = 0.2), AdvanceRecede(2), Swap(3), Reshape(3), Displace(0.5))

# In the trap the condensate is not the uniform mode: on this torus the Penrose-Onsager
# fraction lies 0.03 to 0.08 above G(τ)/N, many errors. Three bosons hold cycles of two and
# of three, so the matrix carries the exchange; the G-sector normalisation of one particle
# alone is tested in test/moves/worm_normalisation.jl and test/moves/worm_head_tail.jl.
@testset "Cells: $N bosons in a trap on a torus in $d dimensions" for (N, d, nbins, base) in
    ((3, 1, 6, 52_000), (3, 2, 4, 53_000))
    β, M, L, λ = 3.0, 6, 3.0, 0.5
    build(seed) = System(HarmonicTrap(1.0); N, M, β, L, dim = d, λ, seed)
    exact = region_matrix_reference(y -> y^2 / 2, β, M, L, λ, N, d, cells(L, nbins))
    # the reference projected on the uniform mode is the Green's function of that mode
    w = fill(sqrt((L / nbins)^d / L^d), nbins^d)
    @test dot(w, exact * w) ≈ ring_trap_greens_function(β, M, L, d, N; mbar = 1)[1] / N
    @test largest_eigenvalue(exact) - dot(w, exact * w) > 0.03
    x = region_replicas(build, worm_set(5), (s, mv) -> (RegionDensityMatrix(s, mv, Cells(nbins)),), seeds(base); steps)
    compare_matrix("trap on a torus, d = $d, N = $N", x, exact)
end

# On a torus without a potential ρ depends on x - x′ only, the natural orbitals are plane
# waves, and the cells hold the uniform one exactly: the Penrose-Onsager fraction is the
# occupation of the zero-momentum mode, which CondensateFraction measures in the same chain.
@testset "Cells: $N free bosons on a torus in $d dimensions, against CondensateFraction" for (N, d, nbins, base) in
    ((3, 1, 5, 54_000), (3, 2, 4, 55_000))
    β, M, L, λ = 1.0, 4, 2.5, 0.5
    build(seed) = System(NoPotential(); N, M, β, L, λ, dim = d, seed)
    moves(s) = (OpenClose(M - 1; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))
    K = nbins^d
    uniform = fill(1 / sqrt(K), K)
    observables(s, mv) = (RegionDensityMatrix(s, mv, Cells(nbins)), CondensateFraction(s, mv))
    extra(o) = [estimate(o[2]).mean, abs(dot(natural_orbital(o[1]).orbital, uniform))]
    x = region_replicas(build, moves, observables, seeds(base); extra, steps)
    exact = region_matrix_reference(y -> 0.0, β, M, L, λ, N, d, cells(L, nbins))
    n₀ = free_greens_function(β, M, L, λ, d, N; mbar = 1)[1] / N
    @test largest_eigenvalue(exact) ≈ n₀
    compare_matrix("free torus, d = $d, N = $N", x[:, 1:(end - 2)], exact)
    P = length(upper(exact))
    # the two estimators of n₀/N agree chain by chain, and the natural orbital is uniform
    @test vanishes(reshape(x[:, P + 1] .- x[:, end - 1], :, 1))
    @test minimum(x[:, end]) > 0.99
end

# In the grand-canonical ensemble the matrix per particle is the ratio Σₙ P(n) ρₙ / Σₙ P(n) n
# of ensemble averages (docs/derivations.md §12.8), with ρₙ = n (ρₙ/n) of the canonical
# reference and P(n) ∝ e^{βμn} Zₙ up to the capacity.
@testset "Cells: free bosons on a ring, grand-canonical, μ = $μ" for (μ, base) in ((0.0, 58_000), (-1.0, 59_000))
    β, M, L, λ, capacity, nbins = 1.0, 4, 2.5, 0.5, 4, 5
    build(seed) = System(NoPotential(); N = 1, M, β, L, λ, dim = 1, seed, ensemble = GrandCanonical(μ; capacity))
    moves(s) = (OpenClose(M - 1; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))
    x = region_replicas(build, moves, (s, mv) -> (RegionDensityMatrix(s, mv, Cells(nbins)),), seeds(base); steps)
    Z = canonical_partition_functions(k -> free_cycle(k, β, L, λ).z, capacity)
    P = grand_canonical_weights(Z, β, μ)
    N = sum(P[n + 1] * n for n in 0:capacity)
    exact = sum(P[n + 1] * n .* region_matrix_reference(y -> 0.0, β, M, L, λ, n, 1, cells(L, nbins)) for n in 1:capacity) ./ N
    compare_matrix("free ring, grand-canonical, μ = $μ", x, exact)
end

# The fraction is the largest eigenvalue of the one-step matrix G_M/N, not a bound of the
# Penrose-Onsager fraction at finite τ: in the trap it lies above the τ → 0 value and above
# one at τ = 0.5, and it grows as the cells shrink, towards the eigenvalue of G_M/N itself.
# Dividing it by the trace of the matrix bounds it by one and is closer in the trap, but on a
# free torus, where the eigenvalue is the occupation of the zero-momentum mode at every τ,
# the trace is above one at order τ and the quotient is biased instead (ADR 0044).
@testset "The fraction at finite τ, exact" begin
    β, L, λ = 3.0, 3.0, 0.5
    trap(M, nbins) = region_matrix_reference(y -> y^2 / 2, β, M, L, λ, 1, 1, cells(L, nbins))
    λ₀ = [largest_eigenvalue(trap(M, 6)) for M in (6, 12, 24, 48)]
    @test λ₀ ≈ [1.0267, 1.0083, 1.0014, 0.9985] atol = 1.0e-4
    @test issorted(λ₀; rev = true) && λ₀[1] > 1
    @test largest_eigenvalue(trap(6, 6)) < largest_eigenvalue(trap(6, 12)) < largest_eigenvalue(trap(6, 24))
    traced = [largest_eigenvalue(A) / sum(A[k, k] for k in axes(A, 1)) for A in trap.((6, 12, 24, 48), 6)]
    @test traced ≈ [0.9937, 0.9963, 0.9972, 0.9975] atol = 1.0e-4
    free(M) = region_matrix_reference(y -> 0.0, 1.0, M, 2.5, λ, 3, 1, cells(2.5, 5))
    for M in (4, 8, 16)
        A = free(M)
        n₀ = free_greens_function(1.0, M, 2.5, λ, 1, 3; mbar = 1)[1] / 3
        @test largest_eigenvalue(A) ≈ n₀ rtol = 1.0e-10
        @test largest_eigenvalue(A) / sum(A[k, k] for k in axes(A, 1)) < n₀ - 1.0e-3
    end
end
