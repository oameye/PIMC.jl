# G-sector estimators (docs/derivations.md §12.7): the Green's function of the uniform mode
# G(gτ) at every gap, the condensate fraction G(τ)/N and the one-body density matrix n(r) from
# worms of one link, all normalised against the Z sector through the constant C of the
# extended weight, against their exact finite-M values for ideal bosons
# (test/helpers/worm_references.jl).
#
# The systems are those of test/moves/worm_normalisation.jl and test/moves/worm_head_tail.jl,
# on which Close is bounded (§12.5), so the replica spread is an error bar. The references do
# not depend on the sector weight, so the move sets of worm_moves are thermalised (which
# tunes it) and then frozen by measure!.
using PIMC, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "worm_references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "replicas.jl"))

"""
Replica matrix of the G-sector estimators of the chains `build(seed)` with the moves
`moves(s)`: per row G(gτ) for g = 1..m̄, then the condensate fraction and its in-chain error
when `condensate`, then n(r) over `nbins` bins when `nbins > 0`.
"""
function estimator_replicas(build, moves, seeds; condensate = false, nbins = 0, thermalisation = 0, steps = 400_000)
    return replicas(seeds) do seed
        s = build(seed)
        mv = moves(s)
        thermalisation > 0 && thermalise!(s, mv; steps = thermalisation)
        measure!(s, mv, (); steps = 20_000)
        G = GreensFunction(s, mv)
        observables = condensate ? (G, CondensateFraction(s, mv)) : (G,)
        n = OneBodyDensityMatrix(s, mv; nbins = max(nbins, 1))
        nbins > 0 && (observables = (observables..., n))
        measure!(s, mv, observables; steps, every = 5)
        row = copy(last(distribution(G)))
        if condensate
            f = estimate(observables[2])
            append!(row, (f.mean, f.error))
        end
        nbins > 0 && append!(row, last(distribution(n)))
        row
    end
end

# Each test compares tens of columns, each with an error from 24 replicas: a deviation
# follows Student's t with 23 degrees of freedom, and five errors are allowed (`vanishes`).
function compare(name, x, exact)
    pulls = (replica_estimates(x)[1] .- exact) ./ replica_estimates(x)[2]
    @info "G-sector estimators, $name" exact = repr(round.(exact; sigdigits = 4)) pulls = repr(round.(pulls; digits = 2))
    @test vanishes(x, exact)
    return nothing
end

seeds(base) = base .+ (1:24)

@testset "Green's function of $N bosons in a trap on a torus, m̄ = $mbar" for (N, mbar, base) in
    ((1, 5, 21_000), (3, 5, 22_000), (2, 3, 23_000))
    β, M, L, d = 3.0, 6, 3.0, 2
    build(seed) = System(HarmonicTrap(1.0); N, M, β, L, dim = d, λ = 0.5, seed)
    moves(s) = (OpenClose(mbar; sector_weight = 0.2), AdvanceRecede(2), Swap(3), Reshape(3), Displace(0.5))
    compare("trap on a torus, N = $N, m̄ = $mbar", estimator_replicas(build, moves, seeds(base)), ring_trap_greens_function(β, M, L, d, N; mbar))
end

@testset "Green's function and condensate fraction of $N free bosons on a torus in $d dimensions, $name" for (N, d, name, base) in
    ((1, 2, "worm moves", 24_000), (3, 2, "worm moves", 25_000), (3, 2, "worm_moves", 26_000), (3, 1, "worm moves", 27_000))
    β, M, L, λ = 1.0, 4, 2.5, 0.5
    build(seed) = System(NoPotential(); N, M, β, L, λ, dim = d, seed)
    explicit(s) = (OpenClose(M - 1; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))
    mbar = name == "worm_moves" ? move_size(worm_moves(build(0))[3]) : M - 1
    x = estimator_replicas(build, name == "worm_moves" ? worm_moves : explicit, seeds(base); condensate = true, thermalisation = name == "worm_moves" ? 20_000 : 0)
    G = free_greens_function(β, M, L, λ, d, N; mbar)
    # for ideal bosons on a torus G does not depend on the time: it is the occupation n₀ of
    # the zero-momentum mode
    @test all(≈(G[1]), G)
    compare("free torus, d = $d, $name, N = $N, m̄ = $mbar", x[:, 1:(mbar + 1)], vcat(G, G[1] / N))
    # the in-chain error of the condensate fraction against the spread of the replicas:
    # with errors that hold, the mean square pull is χ²₂₄/24, between 0.25 and 2.5 but
    # once in 10⁴
    f, err = x[:, mbar + 1], x[:, mbar + 2]
    χ² = sum(abs2, (f .- G[1] / N) ./ err) / length(f)
    @info "condensate fraction, mean square pull of the in-chain errors" χ²
    @test 0.25 < χ² < 2.5
end

"""V(x) = -depth cos²(πx/L): one well on the ring of side L, a periodic potential that does not confine."""
struct CosineRing <: PIMC.AbstractPotential
    depth::Float64
    L::Float64
end
PIMC.potential(V::CosineRing, x::AbstractVector{Float64}) = -V.depth * cospi(x[1] / V.L)^2
PIMC.virial(V::CosineRing, x::AbstractVector{Float64}) = x[1] * π * V.depth / V.L * sinpi(2 * x[1] / V.L)
PIMC.check_dimension(::CosineRing, dim::Int) = dim == 1 ? nothing : throw(ArgumentError("CosineRing is one-dimensional"))

# In a periodic potential G(gτ) falls with g, by a quarter per time step here, so the
# condensate fraction is tested at the gap of one link and not only through the volume.
@testset "Green's function and condensate fraction of $N bosons in a periodic well" for (N, base) in ((1, 30_000), (3, 31_000))
    β, M, L, λ, depth = 1.0, 4, 2.5, 0.5, 2.0
    @test close_ratio_bound(; L, λ, τ = β / M, d = 1, sector_weight = 0.3, mbar = M - 1, vmax = depth) < 100
    build(seed) = System(CosineRing(depth, L); N, M, β, L, λ, dim = 1, seed)
    moves(s) = (OpenClose(M - 1; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))
    x = estimator_replicas(build, moves, seeds(base); condensate = true)
    closed, open, _ = coordinate_chains(y -> -depth * cospi(y / L)^2, β / M, L, λ, N * M)
    G = greens_function_reference(k -> closed[k * M], ℓ -> open[ℓ], N; mbar = M - 1, M, volume = L)
    compare("periodic well, N = $N", x[:, 1:M], vcat(G, G[1] / N))
end

@testset "One-body density matrix of $N free bosons on a ring" for (N, base) in ((1, 28_000), (3, 29_000))
    β, M, L, λ, nbins = 1.0, 4, 2.5, 0.5, 10
    build(seed) = System(NoPotential(); N, M, β, L, λ, dim = 1, seed)
    moves(s) = (OpenClose(M - 1; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))
    x = estimator_replicas(build, moves, seeds(base); nbins)
    exact = free_ring_density_matrix(β, M, L, λ, N; nbins, rmax = L / 2)
    compare("free ring, N = $N", x[:, M:end], exact)
end

# In two dimensions the bins are annuli, whose areas the estimator divides by, and the corners
# of the minimum-image cell beyond L/2 are left out of every bin.
@testset "One-body density matrix of $N free bosons on a torus in two dimensions" for (N, base) in ((1, 32_000), (3, 33_000))
    β, M, L, λ, nbins = 1.0, 4, 2.5, 0.5, 10
    build(seed) = System(NoPotential(); N, M, β, L, λ, dim = 2, seed)
    moves(s) = (OpenClose(M - 1; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))
    x = estimator_replicas(build, moves, seeds(base); nbins)
    exact = free_torus_density_matrix(β, M, L, λ, N; nbins, rmax = L / 2)
    compare("free torus, d = 2, N = $N", x[:, M:end], exact)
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
    x = estimator_replicas(build, moves, seeds(base))
    closed, open, _ = coordinate_chains(y -> ti_scale(τ) * y^2 / 2, τ, L, 0.5, N * M)
    exact = greens_function_reference(k -> closed[k * M]^d, ℓ -> open[ℓ]^d, N; mbar, M, volume = L^d)
    compare("trap on a torus, Takahashi-Imada, N = $N", x, exact)
end

@testset "Contract of the G-sector estimators" begin
    s = System(NoPotential(); N = 2, M = 8, β = 1.0, L = 3.0, seed = 1)
    moves = (OpenClose(4; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))
    other = (OpenClose(4; sector_weight = 0.3), Reshape(2), Displace(1.0))
    G, n, f = GreensFunction(s, moves), OneBodyDensityMatrix(s, moves), CondensateFraction(s, moves)
    @test_throws ArgumentError distribution(G)
    @test_throws ArgumentError distribution(n)
    @test_throws ArgumentError estimate(f)
    # the estimators divide by the C of their own OpenClose, which the moves must hold
    @test_throws ArgumentError GreensFunction(s, (Displace(1.0), Reshape(2)))
    @test_throws ArgumentError measure!(s, other, (G,); steps = 10)
    @test_throws ArgumentError measure!(s, other, (n,); steps = 10)
    @test_throws ArgumentError measure!(s, other, (f,); steps = 10)
    @test_throws ArgumentError OneBodyDensityMatrix(s, moves; rmax = 2.0)
    @test_throws ArgumentError OneBodyDensityMatrix(s, moves; nbins = 0)
    trapped = System(HarmonicTrap(1.0); N = 2, M = 8, β = 1.0, L = 16.0, seed = 1)
    @test_throws ArgumentError CondensateFraction(trapped, moves)
    @test_throws ArgumentError measure!(trapped, moves, (G,); steps = 10)
    # a worm opened with another largest gap belongs to another extended ensemble
    to_sector!(s, (OpenClose(2; sector_weight = 0.3), Reshape(2)), Sector.G)
    @test_throws ArgumentError measure!(s, moves, (G,); steps = 10)
    to_sector!(s, (OpenClose(2; sector_weight = 0.3), Reshape(2)), Sector.Z)
    measure!(s, moves, (G, n, f); steps = 1_000, every = 1)
    t, values = distribution(G)
    @test t ≈ timestep(s) .* (1:4) && length(values) == 4
    @test length(first(distribution(n))) == 50
    @test estimate(f).mean > 0
end
