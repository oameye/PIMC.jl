# Green's function G(k, gτ) of the plane waves of the torus at every gap and the condensate
# fraction G(τ)/N (docs/derivations.md §12.7), from worms of one link, normalised against the Z
# sector through the constant C of the extended weight, against their exact finite-M values:
# ideal bosons, a trap and a periodic well on the torus, and the grid of momenta in a well along
# one axis (test/helpers/worm_references.jl).
#
# The systems are those of test/moves/worm_normalisation.jl and test/moves/worm_head_tail.jl,
# on which Close is bounded (§12.5), so the replica spread is an error bar. The references do
# not depend on the sector weight, so the move sets of worm_moves are thermalised (which
# tunes it) and then frozen by measure!. At 10⁵ steps end candidates drawn from a link 10 % too
# wide, or weighed without the potential, are found at 9 errors or more in every test but the
# Takahashi-Imada ones, whose negative control sets their steps.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "worm_estimators.jl"))
include(joinpath(@__DIR__, "..", "helpers", "cosine_lattice.jl"))

@testset "Green's function at |n| ≤ 2 of $N bosons in a trap on a torus, m̄ = $mbar" for (N, mbar, base) in
    ((1, 5, 21_000), (3, 5, 22_000), (2, 3, 23_000))
    β, M, L, d = 3.0, 6, 3.0, 2
    build(seed) = System(HarmonicTrap(1.0); N, M, β, L, dim = d, λ = 0.5, seed)
    moves(s) = (OpenClose(mbar; sector_weight = 0.2), AdvanceRecede(2), Swap(3), Reshape(3), Displace(0.5))
    x = estimator_replicas(build, moves, seeds(base); nmax = 2, steps = 100_000)
    G = vec(ring_trap_greens_function(β, M, L, d, N; mbar, nmax = 2))
    compare("trap on a torus, N = $N, m̄ = $mbar", x[:, eachindex(G)], G)
    compare_errors("trap on a torus, N = $N, m̄ = $mbar", x, G)
end

@testset "Green's function and condensate fraction of $N free bosons on a torus in $d dimensions, $name" for (N, d, name, base) in
    ((1, 2, "worm moves", 24_000), (3, 2, "worm moves", 25_000), (3, 2, "worm_moves", 26_000), (3, 1, "worm moves", 27_000))
    β, M, L, λ = 1.0, 4, 2.5, 0.5
    build(seed) = System(NoPotential(); N, M, β, L, λ, dim = d, seed)
    explicit(s) = (OpenClose(M - 1; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))
    mbar = name == "worm_moves" ? move_size(worm_moves(build(0))[3]) : M - 1
    x = estimator_replicas(build, name == "worm_moves" ? worm_moves : explicit, seeds(base); nmax = 2, condensate = true, steps = 100_000, thermalisation = name == "worm_moves" ? 20_000 : 0)
    G = free_greens_function(β, M, L, λ, d, N; mbar, nmax = 2)
    # for ideal bosons on a torus G(0, t) does not depend on the time: it is the occupation n₀
    # of the zero-momentum mode; G(k, t) = e^{λk²t} n_k grows with t
    @test size(G, 1) == (d == 1 ? 3 : 4) # |n|² = 0, 1, 4 on the ring and 0, 1, 2, 4 on the square torus
    @test all(≈(G[1, 1]), G[1, :]) && all(issorted, eachrow(G))
    G = vec(G)
    columns = length(G)
    compare("free torus, d = $d, $name, N = $N, m̄ = $mbar", x[:, 1:(columns + 1)], vcat(G, G[1] / N))
    # the in-chain error of the condensate fraction against the spread of the replicas:
    # with errors that hold, the mean square pull is χ²₂₄/24, between 0.25 and 2.5 but
    # once in 10⁴
    f, err = x[:, columns + 1], x[:, columns + 2]
    χ² = sum(abs2, (f .- G[1] / N) ./ err) / length(f)
    @info "condensate fraction, mean square pull of the in-chain errors" χ²
    @test 0.25 < χ² < 2.5
    compare_errors("free torus, d = $d, $name, N = $N, m̄ = $mbar", x, G)
end

# In a periodic potential G(gτ) falls with g, by a quarter per time step here, so the
# condensate fraction is tested at the gap of one link and not only through the volume.
@testset "Green's function and condensate fraction of $N bosons in a periodic well" for (N, base) in ((1, 30_000), (3, 31_000))
    β, M, L, λ, depth = 1.0, 4, 2.5, 0.5, 2.0
    @test close_ratio_bound(; L, λ, τ = β / M, d = 1, sector_weight = 0.3, mbar = M - 1, vmax = depth) < 100
    build(seed) = System(CosineLattice(depth, L); N, M, β, L, λ, dim = 1, seed)
    moves(s) = (OpenClose(M - 1; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))
    x = estimator_replicas(build, moves, seeds(base); nmax = 2, condensate = true, steps = 100_000)
    closed, open, moments = coordinate_chains(y -> -depth * cospi(y / L)^2, β / M, L, λ, N * M)
    G = vec(greens_function_reference(k -> closed[k * M], ℓ -> open[ℓ], N; mbar = M - 1, M, volume = L, nmax = 2, cosine = (ℓ, q) -> moments[ℓ, q]))
    compare("periodic well, N = $N", x[:, 1:(length(G) + 1)], vcat(G, G[1] / N))
    compare_errors("periodic well, N = $N", x, G)
end

"""V(x) = -depth cos²(πx₁/L): a well along the first axis of the square torus of side L, free along the second."""
struct CosineSlab <: PathIntegralMonteCarlo.AbstractPotential
    depth::Float64
    L::Float64
end
PathIntegralMonteCarlo.potential(V::CosineSlab, x::AbstractVector{Float64}) = -V.depth * cospi(x[1] / V.L)^2
PathIntegralMonteCarlo.virial(V::CosineSlab, x::AbstractVector{Float64}) = x[1] * π * V.depth / V.L * sinpi(2 * x[1] / V.L)
PathIntegralMonteCarlo.check_dimension(::CosineSlab, dim::Int) = dim == 2 ? nothing : throw(ArgumentError("CosineSlab is two-dimensional"))

# The well breaks the rotations of the square: G at n = (1, 0) across the well and at
# (0, 1) along the free axis differ, by a third to a factor of two at the gap of one link,
# and the shell |n| = 1 holds both. The grid resolves every vector of |n_a| ≤ 2; the reference
# is the product of the moments of the well along the first axis and of the free torus along
# the second. A potential with the symmetry of the square, as the trap, has one value per orbit
# of it and cannot tell a row of the grid from its image under the square group.
@testset "Green's function on the grid |n_a| ≤ 2 of $N bosons in a well along one axis" for (N, base) in ((1, 44_000), (3, 45_000))
    β, M, L, λ, depth = 1.0, 4, 2.5, 0.5, 2.0
    τ = β / M
    @test close_ratio_bound(; L, λ, τ, d = 2, sector_weight = 0.3, mbar = M - 1, vmax = depth) < 100
    build(seed) = System(CosineSlab(depth, L); N, M, β, L, λ, dim = 2, seed)
    moves(s) = (OpenClose(M - 1; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))
    x = estimator_replicas(build, moves, seeds(base); nmax = 2, momenta = MomentumGrid(), steps = 100_000)
    closed, open, moments = coordinate_chains(y -> -depth * cospi(y / L)^2, τ, L, λ, N * M)
    G = greens_function_reference(
        k -> closed[k * M] * free_cycle(k, β, L, λ).z, ℓ -> open[ℓ] * L, N; mbar = M - 1, M, volume = L^2, d = 2, nmax = 2,
        cosines = ((ℓ, q) -> moments[ℓ, q], (ℓ, q) -> free_cosine(ℓ, q, τ, L, λ)), rows = momentum_grid_reference(2, 2),
    )
    image = reshape(G, 5, 5, :)
    @test image[4, 3, 1] > 1.3 * image[3, 4, 1]
    G = vec(G)
    compare("well along one axis, grid, N = $N", x[:, eachindex(G)], G)
    compare_errors("well along one axis, grid, N = $N", x, G)
end

# Under the Takahashi-Imada action every bead, the head and the tail included, carries the
# effective potential W = V + (τ²λ/12)|∇V|², which for the unit trap with λ = 1/2 is the trap
# a x²/2 with a = 1 + τ²/12 (test/helpers/references.jl). The reference is that of the
# primitive action in the stiffer trap, at the same finite M.
@testset "Green's function of $N bosons in a trap on a torus under Takahashi-Imada" for (N, base) in ((1, 34_000), (3, 35_000))
    β, M, L, d, mbar = 3.0, 6, 3.0, 2, 5
    τ = β / M
    @test close_ratio_bound(; L, λ = 0.5, τ, d, sector_weight = 0.2, mbar, vmax = ti_scale(τ) * d * L^2 / 8) < 100
    build(seed) = System(HarmonicTrap(1.0); N, M, β, L, dim = d, λ = 0.5, action = TakahashiImada(), seed)
    moves(s) = (OpenClose(mbar; sector_weight = 0.2), AdvanceRecede(2), Swap(3), Reshape(3), Displace(0.5))
    x = estimator_replicas(build, moves, seeds(base); nmax = 2)
    exact = vec(ring_trap_greens_function(β, M, L, d, N; mbar, nmax = 2, stiffness = ti_scale(τ)))
    compare("trap on a torus, Takahashi-Imada, N = $N", x[:, eachindex(exact)], exact)
    compare_errors("trap on a torus, Takahashi-Imada, N = $N", x, exact)
    # negative control: the same run rejects the primitive reference, the unit trap, by 7 and
    # 8 standard errors, so the comparison resolves the term of order τ² and keeps its steps
    @test !vanishes(x[:, eachindex(exact)], vec(ring_trap_greens_function(β, M, L, d, N; mbar, nmax = 2)))
end
