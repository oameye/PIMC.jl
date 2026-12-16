# The one-body density matrix n(r) from worms of one link (docs/derivations.md §12.7), against
# its exact finite-M value: ideal bosons on a ring and on a torus, bosons in a periodic well and
# two bosons with a harmonic attraction, normalised to the particle number
# through the closed sector (test/helpers/worm_references.jl).
#
# The systems are those of test/moves/worm_normalisation.jl, on which Close is bounded
# (§12.5), so the replica spread is an error bar. The steps are such that end
# candidates drawn from a link 10 % too wide, or weighed without the potential, are found at
# 6 errors or more: 2·10⁵ for one particle and 4·10⁵ for three.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "worm_estimators.jl"))
include(joinpath(@__DIR__, "..", "helpers", "cosine_lattice.jl"))

@testset "One-body density matrix of $N free bosons on a ring" for (N, base, steps) in ((1, 28_000, 200_000), (3, 29_000, 400_000))
    β, M, L, λ, nbins = 1.0, 4, 2.5, 0.5, 10
    build(seed) = System(NoPotential(); N, M, β, L, λ, dim = 1, seed)
    moves(s) = (OpenClose(M - 1; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))
    x = estimator_replicas(build, moves, seeds(base); nbins, steps)
    exact = free_ring_density_matrix(β, M, L, λ, N; nbins, rmax = L / 2)
    compare("free ring, N = $N", x[:, M:(M + nbins - 1)], exact)
end

# In two dimensions the bins are annuli, whose areas the estimator divides by, and the corners
# of the minimum-image cell beyond L/2 are left out of every bin.
@testset "One-body density matrix of $N free bosons on a torus in two dimensions" for (N, base, steps) in ((1, 32_000, 200_000), (3, 33_000, 400_000))
    β, M, L, λ, nbins = 1.0, 4, 2.5, 0.5, 10
    build(seed) = System(NoPotential(); N, M, β, L, λ, dim = 2, seed)
    moves(s) = (OpenClose(M - 1; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))
    x = estimator_replicas(build, moves, seeds(base); nbins, steps)
    exact = free_torus_density_matrix(β, M, L, λ, N; nbins, rmax = L / 2)
    compare("free torus, d = 2, N = $N", x[:, M:(M + nbins - 1)], exact)
end

# The end regrowth weighs its candidates with the potential: n(r) in the periodic well against
# the transfer matrix of the open chain, whose ends feel the well.
@testset "One-body density matrix of $N bosons in a periodic well" for (N, base, steps) in ((1, 36_000, 200_000), (3, 37_000, 400_000))
    β, M, L, λ, depth, nbins = 1.0, 4, 2.5, 0.5, 2.0, 10
    build(seed) = System(CosineLattice(depth, L); N, M, β, L, λ, dim = 1, seed)
    moves(s) = (OpenClose(M - 1; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))
    x = estimator_replicas(build, moves, seeds(base); nbins, steps)
    exact = chain_density_matrix(y -> -depth * cospi(y / L)^2, β, M, L, λ, N; nbins)
    compare("periodic well, n(r), N = $N", x[:, M:(M + nbins - 1)], exact)
end

# The end regrowth weighs its candidates with the pair action: n(r) of two bosons on the ring
# with a strong harmonic attraction against the transfer matrix of the pair
# (`pair_density_matrix`). The grid error is of second order in the spacing, so the reference
# is extrapolated from 20 and 40 points per coordinate, which agrees with the extrapolation
# from 40 and 60 points to 2·10⁻⁴, 0.03 of the error. Without the pair weights the largest
# deviation over the bins is 12 errors at the 2·10⁵ steps used here.
@testset "One-body density matrix of two bosons on a ring with a harmonic attraction" begin
    β, M, L, λ, κ, nbins = 1.0, 4, 2.5, 0.5, 10.0, 10
    build(seed) = System(NoPotential(), HarmonicInteraction(κ); N = 2, M, β, L, λ, dim = 1, seed)
    moves(s) = (OpenClose(M - 1; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))
    x = estimator_replicas(build, moves, seeds(46_000); nbins, steps = 200_000)
    coarse, fine = (pair_density_matrix(y -> 0.0, r -> κ * r^2 / 2, β, M, L, λ; nbins, n) for n in (20, 40))
    compare("harmonic pair on a ring, n(r)", x[:, M:(M + nbins - 1)], richardson(fine, coarse))
end
