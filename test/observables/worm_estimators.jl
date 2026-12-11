# G-sector estimators (docs/derivations.md §12.7): the Green's function G(k, gτ) of the plane
# waves of the torus at every gap, the condensate fraction G(τ)/N and the one-body density matrix n(r) from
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
include(joinpath(@__DIR__, "..", "helpers", "cosine_lattice.jl"))

"""
Replica matrix of the G-sector estimators of the chains `build(seed)` with the moves
`moves(s)`: per row G(k, gτ) for the rows of `momenta` at `nmax` and g = 1..m̄ (momenta first),
then the condensate fraction and its in-chain error when `condensate`, then n(r) over
`nbins` bins when `nbins > 0`, and last the in-chain errors of G(k, gτ), in the order of its
values. G and n(r) regrow `regrowths` candidates of each end.
"""
function estimator_replicas(
        build, moves, seeds; nmax = 0, momenta = MomentumShells(), condensate = false, nbins = 0, regrowths = 4, thermalisation = 0, steps = 400_000,
    )
    return replicas(seeds) do seed
        s = build(seed)
        mv = moves(s)
        thermalisation > 0 && thermalise!(s, mv; steps = thermalisation)
        measure!(s, mv, (); steps = 20_000)
        G = GreensFunction(s, mv, momenta; nmax, regrowths)
        observables = condensate ? (G, CondensateFraction(s, mv)) : (G,)
        n = OneBodyDensityMatrix(s, mv; nbins = max(nbins, 1), regrowths)
        nbins > 0 && (observables = (observables..., n))
        measure!(s, mv, observables; steps, every = 5)
        e = distribution(G)
        row = vec(e.mean)
        if condensate
            f = estimate(observables[2])
            append!(row, (f.mean, f.error))
        end
        nbins > 0 && append!(row, distribution(n).mean)
        append!(row, vec(e.error))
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

# The in-chain errors of G(k, gτ), the last columns of the replica matrix: replica r
# contributes the pull (value - exact)/error of point mod1(r, P) of the P points, chosen by
# its index before anything is sampled, so that the pulls of different replicas are
# independent. With errors that hold the mean square pull is χ²₂₄/24, between 0.25 and 2.5
# but once in 10⁴; errors that ignore the autocorrelation give a larger one.
function compare_errors(name, x, exact)
    P = length(exact)
    first_error = size(x, 2) - P
    pulls = [(x[r, mod1(r, P)] - exact[mod1(r, P)]) / x[r, first_error + mod1(r, P)] for r in axes(x, 1)]
    χ² = sum(abs2, pulls) / length(pulls)
    @info "G-sector estimators, $name, mean square pull of the in-chain errors of G" χ²
    @test 0.25 < χ² < 2.5
    return nothing
end

seeds(base) = base .+ (1:24)

@testset "Green's function at |n| ≤ 2 of $N bosons in a trap on a torus, m̄ = $mbar" for (N, mbar, base) in
    ((1, 5, 21_000), (3, 5, 22_000), (2, 3, 23_000))
    β, M, L, d = 3.0, 6, 3.0, 2
    build(seed) = System(HarmonicTrap(1.0); N, M, β, L, dim = d, λ = 0.5, seed)
    moves(s) = (OpenClose(mbar; sector_weight = 0.2), AdvanceRecede(2), Swap(3), Reshape(3), Displace(0.5))
    x = estimator_replicas(build, moves, seeds(base); nmax = 2)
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
    x = estimator_replicas(build, name == "worm_moves" ? worm_moves : explicit, seeds(base); nmax = 2, condensate = true, thermalisation = name == "worm_moves" ? 20_000 : 0)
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
    x = estimator_replicas(build, moves, seeds(base); nmax = 2, condensate = true)
    closed, open, moments = coordinate_chains(y -> -depth * cospi(y / L)^2, β / M, L, λ, N * M)
    G = vec(greens_function_reference(k -> closed[k * M], ℓ -> open[ℓ], N; mbar = M - 1, M, volume = L, nmax = 2, cosine = (ℓ, q) -> moments[ℓ, q]))
    compare("periodic well, N = $N", x[:, 1:(length(G) + 1)], vcat(G, G[1] / N))
    compare_errors("periodic well, N = $N", x, G)
end

"""V(x) = -depth cos²(πx₁/L): a well along the first axis of the square torus of side L, free along the second."""
struct CosineSlab <: PIMC.AbstractPotential
    depth::Float64
    L::Float64
end
PIMC.potential(V::CosineSlab, x::AbstractVector{Float64}) = -V.depth * cospi(x[1] / V.L)^2
PIMC.virial(V::CosineSlab, x::AbstractVector{Float64}) = x[1] * π * V.depth / V.L * sinpi(2 * x[1] / V.L)
PIMC.check_dimension(::CosineSlab, dim::Int) = dim == 2 ? nothing : throw(ArgumentError("CosineSlab is two-dimensional"))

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
    x = estimator_replicas(build, moves, seeds(base); nmax = 2, momenta = MomentumGrid())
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

@testset "One-body density matrix of $N free bosons on a ring" for (N, base) in ((1, 28_000), (3, 29_000))
    β, M, L, λ, nbins = 1.0, 4, 2.5, 0.5, 10
    build(seed) = System(NoPotential(); N, M, β, L, λ, dim = 1, seed)
    moves(s) = (OpenClose(M - 1; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))
    x = estimator_replicas(build, moves, seeds(base); nbins)
    exact = free_ring_density_matrix(β, M, L, λ, N; nbins, rmax = L / 2)
    compare("free ring, N = $N", x[:, M:(M + nbins - 1)], exact)
end

# In two dimensions the bins are annuli, whose areas the estimator divides by, and the corners
# of the minimum-image cell beyond L/2 are left out of every bin.
@testset "One-body density matrix of $N free bosons on a torus in two dimensions" for (N, base) in ((1, 32_000), (3, 33_000))
    β, M, L, λ, nbins = 1.0, 4, 2.5, 0.5, 10
    build(seed) = System(NoPotential(); N, M, β, L, λ, dim = 2, seed)
    moves(s) = (OpenClose(M - 1; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))
    x = estimator_replicas(build, moves, seeds(base); nbins)
    exact = free_torus_density_matrix(β, M, L, λ, N; nbins, rmax = L / 2)
    compare("free torus, d = 2, N = $N", x[:, M:(M + nbins - 1)], exact)
end

# The end regrowth weighs its candidates with the potential: n(r) in the periodic well against
# the transfer matrix of the open chain, whose ends feel the well.
@testset "One-body density matrix of $N bosons in a periodic well" for (N, base) in ((1, 36_000), (3, 37_000))
    β, M, L, λ, depth, nbins = 1.0, 4, 2.5, 0.5, 2.0, 10
    build(seed) = System(CosineLattice(depth, L); N, M, β, L, λ, dim = 1, seed)
    moves(s) = (OpenClose(M - 1; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))
    x = estimator_replicas(build, moves, seeds(base); nbins)
    exact = chain_density_matrix(y -> -depth * cospi(y / L)^2, β, M, L, λ, N; nbins)
    compare("periodic well, n(r), N = $N", x[:, M:(M + nbins - 1)], exact)
end

# The end regrowth weighs its candidates with the pair action: n(r) of two bosons on the ring
# with a strong harmonic attraction against the transfer matrix of the pair
# (`pair_density_matrix`). The grid error is of second order in the spacing, so the reference
# is extrapolated from 20 and 40 points per coordinate, which agrees with the extrapolation
# from 40 and 60 points to 3·10⁻⁶. Without the pair weights the largest deviation over the bins is
# 20 errors at 4·10⁵ steps and 14 at the 2·10⁵ used here.
@testset "One-body density matrix of two bosons on a ring with a harmonic attraction" begin
    β, M, L, λ, κ, nbins = 1.0, 4, 2.5, 0.5, 10.0, 10
    build(seed) = System(NoPotential(), HarmonicInteraction(κ); N = 2, M, β, L, λ, dim = 1, seed)
    moves(s) = (OpenClose(M - 1; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))
    x = estimator_replicas(build, moves, seeds(46_000); nbins, steps = 200_000)
    coarse, fine = (pair_density_matrix(y -> 0.0, r -> κ * r^2 / 2, β, M, L, λ; nbins, n) for n in (20, 40))
    compare("harmonic pair on a ring, n(r)", x[:, M:(M + nbins - 1)], richardson(fine, coarse))
end

# In two dimensions and with three bosons there is no exact interacting G(k, gτ) or n(r) at
# hand: there both agree with the estimators of the stored ends (regrowths = 0). The two come
# from independent replicas and both are unbiased, so the difference of their replica means has
# zero mean, with the errors of the two added in quadrature. The strong harmonic attraction
# makes the pair weights matter: at 4·10⁵ steps, without them the regrown n(0) is low by a
# quarter, 13 errors, and G(k, τ) at |n| = 1 is off by 44 errors; at the 2·10⁵ steps used for
# it the largest deviation over the values is 29 errors, and over the bins of n(r) 9. Without
# them the contact interaction is off by 8 errors at 4·10⁵ steps, which it keeps. The contact
# interaction gives candidates inside the hard core, of weight zero; its box is the smallest a
# pair propagator takes at this τ, L = 8√(2λτ) = 4. At the gap M - 1 the links of the two ends lie on one slice and couple
# through the pair action, so the stored ends are used there.
@testset "End regrowth of G(k, gτ) and n(r) agrees with the stored ends, $name" for (name, U, L, base, steps) in
    (("harmonic attraction", HarmonicInteraction(10.0), 2.5, 38_000, 200_000), ("contact interaction", ContactInteraction(3.0; rmax = 1.2, ngrid = 32), 4.0, 42_000, 400_000))
    β, M, λ, nbins, nmax = 1.0, 4, 0.5, 10, 2
    shells, columns = 4, 4 * (M - 1) # |n|² = 0, 1, 2, 4 at the gaps g = 1..M - 1
    build(seed) = System(NoPotential(), U; N = 3, M, β, L, λ, dim = 2, seed)
    moves(s) = (OpenClose(M - 1; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))
    values = 1:(columns + nbins)
    regrown = estimator_replicas(build, moves, seeds(base); nmax, nbins, steps)[:, values]
    stored = estimator_replicas(build, moves, seeds(base + 1_000); nmax, nbins, regrowths = 0, steps)[:, values]
    compare("$name, regrown - stored", regrown .- stored, zeros(length(values)))
    # The regrowth lowers the variance pooled over the bins of n(r), by 5 to 7 here, and over
    # the values of G at k ≠ 0 and g ≤ M - 2, by 3.4 to 5. A ratio of two variances from 24
    # replicas each is the true one over an F(23, 23) variable, which exceeds 3.4 with
    # probability 3·10⁻³, so a pooled ratio falls below one only if the regrowth did not help.
    # Each value alone would not do: the smallest of their ratios is 1.7, which F(23, 23)
    # exceeds with probability 0.1.
    pooled(x, j) = sum(abs2, last(replica_estimates(x[:, j])))
    density, regrown_G = (columns + 1):(columns + nbins), [(g - 1) * shells + i for g in 1:(M - 2) for i in 2:shells]
    @info "$name, pooled variance ratios of the end regrowth" density = pooled(stored, density) / pooled(regrown, density) G = pooled(stored, regrown_G) / pooled(regrown, regrown_G)
    @test pooled(stored, density) > pooled(regrown, density)
    @test pooled(stored, regrown_G) > pooled(regrown, regrown_G)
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
    # negative control: the same run rejects the primitive reference, the unit trap, by 5 to
    # 11 standard errors over seeds, so the comparison resolves the term of order τ²
    @test !vanishes(x[:, eachindex(exact)], vec(ring_trap_greens_function(β, M, L, d, N; mbar, nmax = 2)))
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
    # the cube |n_a| ≤ nmax of the momentum vectors holds at most 10⁴ of them: nmax ≤ 49 on
    # the square torus, ≤ 4999 on the ring
    @test_throws ArgumentError GreensFunction(s, moves; nmax = -1)
    @test_throws ArgumentError GreensFunction(s, moves; nmax = 1, regrowths = -1)
    @test_throws ArgumentError GreensFunction(s, moves; nmax = 50)
    @test_throws ArgumentError GreensFunction(s, moves; nmax = UInt8(200))
    @test GreensFunction(s, moves; nmax = 49) isa GreensFunction
    # the shells |n|² = 0, 1, 2, 4 of the square torus, and |n|² = 0, 1, 4, 9 of the ring
    Gk, Gs = GreensFunction(s, moves; nmax = 2), GreensFunction(s, moves; nmax = 2, regrowths = 0)
    ring = System(NoPotential(); N = 2, M = 8, β = 1.0, L = 3.0, dim = 1, seed = 1)
    ring_moves = (OpenClose(4; sector_weight = 0.3), Reshape(2), Displace(1.0))
    G1 = GreensFunction(ring, ring_moves; nmax = 3)
    measure!(ring, ring_moves, (G1,); steps = 1_000, every = 1)
    k, t = distribution(G1).axis
    @test k ≈ 2π / 3 .* (0:3) && t ≈ timestep(ring) .* (1:4)
    # a cut-off of any integer type is one number: 201 shells on the ring
    G200 = GreensFunction(ring, ring_moves; nmax = UInt8(200))
    measure!(ring, ring_moves, (G200,); steps = 1_000, every = 1)
    @test size(distribution(G200).mean) == (201, 4) && distribution(G200).axis[1] ≈ 2π / 3 .* (0:200)
    # the estimator reads the head-tail displacement along every axis it was built for
    @test_throws ArgumentError measure!(ring, moves, (G,); steps = 10)
    @test_throws ArgumentError measure!(s, other, (G,); steps = 10)
    @test_throws ArgumentError measure!(s, other, (n,); steps = 10)
    @test_throws ArgumentError measure!(s, other, (f,); steps = 10)
    @test_throws ArgumentError OneBodyDensityMatrix(s, moves; rmax = 2.0)
    @test_throws ArgumentError OneBodyDensityMatrix(s, moves; nbins = 0)
    @test_throws ArgumentError OneBodyDensityMatrix(s, moves; regrowths = -1)
    trapped = System(HarmonicTrap(1.0); N = 2, M = 8, β = 1.0, L = 16.0, seed = 1)
    @test_throws ArgumentError CondensateFraction(trapped, moves)
    @test_throws ArgumentError measure!(trapped, moves, (G,); steps = 10)
    # a worm opened with another largest gap belongs to another extended ensemble
    to_sector!(s, (OpenClose(2; sector_weight = 0.3), Reshape(2)), Sector.G)
    @test_throws ArgumentError measure!(s, moves, (G,); steps = 10)
    to_sector!(s, (OpenClose(2; sector_weight = 0.3), Reshape(2)), Sector.Z)
    # the grid of the stored ends, which the bit-identity checks below compare with Gs
    Gg = GreensFunction(s, moves, MomentumGrid(); nmax = 2, regrowths = 0)
    measure!(s, moves, (G, Gk, Gs, Gg, n, f); steps = 1_000, every = 1)
    (k, t), values = distribution(G)
    @test k == [0.0] && t ≈ timestep(s) .* (1:4) && size(values) == (1, 4)
    e = distribution(Gk)
    @test e.axis[1] ≈ 2π / 3 .* [0, 1, √2, 2] && e.axis[2] == t
    @test size(e.mean) == size(e.error) == (4, 4)
    # the uniform mode, the first row, does not depend on the ends: without regrowths it has
    # the arithmetic of nmax = 0 to the bit, with them up to the rounding of the normalised
    # weights, whose sum is one to 10⁻¹⁶ per sample
    es = distribution(Gs)
    @test es.mean[1, :] == vec(values) && es.error[1, :] == vec(distribution(G).error)
    @test e.mean[1, :] ≈ vec(values) rtol = 1.0e-12
    @test e.error[1, :] ≈ vec(distribution(G).error) rtol = 1.0e-9
    # the grid resolves every vector of the cube |n_a| ≤ 2, the first component fastest: of the
    # stored ends, as Gs, its centre is the uniform mode to the bit, it is even in n, and its
    # mean over a shell is the value of that shell in Gs
    grid = distribution(Gg)
    @test grid.axis[1] ≈ 2π / 3 .* (-2:2) && grid.axis[2] == e.axis[2]
    @test size(grid.mean) == size(grid.error) == (25, 4)
    image = reshape(grid.mean, 5, 5, :)
    @test image[3, 3, :] == vec(values) && reshape(grid.error, 5, 5, :)[3, 3, :] == vec(distribution(G).error)
    @test image ≈ image[end:-1:1, end:-1:1, :]
    @test (image[4, 3, :] .+ image[2, 3, :] .+ image[3, 4, :] .+ image[3, 2, :]) ./ 4 ≈ es.mean[2, :]
    @test (image[5, 3, :] .+ image[1, 3, :] .+ image[3, 5, :] .+ image[3, 1, :]) ./ 4 ≈ es.mean[4, :]
    # the shells are the default set of momenta, and the set is a parameter of the type
    @test Gk isa GreensFunction{MomentumShells} && Gg isa GreensFunction{MomentumGrid}
    @test typeof(distribution(Gk)) == typeof(grid)
    @test GreensFunction(s, moves, MomentumGrid(); nmax = 49) isa GreensFunction
    @test_throws ArgumentError GreensFunction(s, moves, MomentumGrid(); nmax = 50)
    # 99² vectors at 103 gaps exceed the 10⁶ points of the histogram, and the error names the cut-off
    long = System(NoPotential(); N = 1, M = 104, β = 1.0, L = 3.0, dim = 2, seed = 1)
    @test_throws "nmax = 49" GreensFunction(long, (OpenClose(103; sector_weight = 0.3), Reshape(2)), MomentumGrid(); nmax = 49)
    @test length(distribution(n).axis) == 50
    @test estimate(f).mean > 0
end
