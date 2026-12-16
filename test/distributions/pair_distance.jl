# Distribution of the pair distance against exact results: the Gaussian relative coordinate
# of two particles bound by a harmonic pair potential, the uniform pair of free
# distinguishable particles on the torus with the measure of the minimum-image distance, and
# the bunching of free bosons from the sum over permutation cycles.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "distributions.jl"))

# Probability of each distance bin, conditioned on a distance below rmax as the histogram
# is; the last bin is left out because the bins sum to one.
function bin_probabilities(g)
    r, P = distribution(g)
    return (P .* step(r))[1:(end - 1)]
end

# `exact(r)` is the probability of a distance below r; returns the conditional bin probabilities.
function conditional_bins(exact, rmax, nbins)
    below = exact.(range(0, rmax; length = nbins + 1))
    return (diff(below) ./ last(below))[1:(end - 1)]
end

function replicas(build, default_moves, observable; replicas = 30, steps = 25_000)
    return reduce(
        hcat, map(1:replicas) do r
            s = build(r)
            moves = default_moves(s)
            g = observable(s)
            thermalise!(s, moves; steps = 20_000)
            measure!(s, moves, (g,); steps)
            bin_probabilities(g)
        end
    )
end

@testset "Harmonic pair: the pair distance is Rayleigh distributed" begin
    # The relative coordinate (mass 1/2, ω² = 1 + 2κ) is Gaussian per slice with the
    # finite-M variance s² per coordinate, so in two dimensions P(r < a) = 1 - exp(-a²/2s²).
    β, M, κ, rmax, nbins = 1.0, 10, 2.0, 2.4, 8
    s2 = mode_x2(periodic(M), β / M, relative_ω(κ), M, 0.5)
    exact = conditional_bins(r -> 1 - exp(-r^2 / (2 * s2)), rmax, nbins)
    x = replicas(
        r -> System(HarmonicTrap(1.0), HarmonicInteraction(κ); N = 2, M, β, L = 200.0, dim = 2, λ = 0.5, seed = 2000 + r, initial_extent = 2.0),
        s -> (Displace(1.0), Reshape(5)), s -> PairDistance(s; nbins, rmax),
    )
    p, F = hotelling(x, exact)
    @info "harmonic pair, distinguishable" F p
    @test p > P_MIN
end

@testset "Free distinguishable particles: uniform pair on the torus" begin
    # The displacement of a pair is uniform over the box, so the distance below r has the
    # probability of the disc of radius r inside the box, corners included up to L/√2.
    β, M, L, nbins = 1.0, 8, 4.0, 8
    rmax = L / sqrt(2)
    exact = conditional_bins(r -> disc_in_box(r, L) / L^2, rmax, nbins)
    x = replicas(
        r -> System(NoPotential(); N = 3, M, β, L, dim = 2, λ = 0.5, seed = 3000 + r),
        s -> (Displace(1.0), Reshape(4)), s -> PairDistance(s; nbins, rmax),
    )
    p, F = hotelling(x, exact)
    @info "free distinguishable particles" F p
    @test disc_in_box(L / 2, L) ≈ π * L^2 / 4
    @test disc_in_box(rmax, L) ≈ L^2
    @test p > P_MIN
end

@testset "Free bosons on the torus: the exact pair density is normalised, N = $N" for N in 2:4
    # The density is periodic and smooth on the box, so the rectangle rule on a regular grid
    # converges spectrally to its integral over the torus.
    β, L, λ, n = 1.0, 4.0, 0.5, 32
    grid = range(-L / 2; step = L / n, length = n)
    total = sum(free_boson_pair_density((x, y), β, L, λ, N) for x in grid, y in grid) * (L / n)^2
    @test total ≈ 1 rtol = 1.0e-12
end

@testset "Free bosons on the torus bunch, $name moves" for (name, default_moves) in
    (("canonical", canonical_moves), ("worm", worm_moves))
    β, M, L, λ, N, nbins = 1.0, 8, 4.0, 0.5, 3, 8
    rmax = L / 2
    density(Δ) = free_boson_pair_density(Δ, β, L, λ, N)
    exact = conditional_bins(r -> annulus_integral(density, 0.0, r), rmax, nbins)
    uniform = conditional_bins(r -> disc_in_box(r, L) / L^2, rmax, nbins)
    # the exchange term enhances short distances by more than the test resolves
    @test exact[1] > 1.3 * uniform[1]
    x = replicas(r -> System(NoPotential(); N, M, β, L, dim = 2, λ, seed = 4000 + r), default_moves, s -> PairDistance(s; nbins, rmax))
    p, F = hotelling(x, exact)
    @info "free bosons, $name moves" F p hotelling(x, uniform)
    @test p > P_MIN
    @test first(hotelling(x, uniform)) < P_MIN
end

# Up to three bosons in a one-dimensional trap with a harmonic pair, grand-canonical: the
# histogram sums the pairs of every sample, so N particles count with P(N) N(N - 1)/2 and
# the distance distribution is the mixture of the two- and three-boson ones with weights
# P(2) and 3 P(3) (docs/derivations.md §12.9). The average of the per-sample histograms
# weights them with P(2) and P(3).
@testset "Interacting bosons in a trap, grand-canonical: pair distance distribution" begin
    β, M, μ, κ, L, capacity, rmax, nbins = 1.0, 10, 1.5, 1.0, 12.0, 3, 2.4, 8
    two, three = trapped_pair_mixture(β, M, 2; κ), trapped_pair_mixture(β, M, 3; κ)
    @test sum(w * σ² for (w, σ²) in two) ≈ exact_pair_r2(β, M, 1; κ, bosons = true)
    @test sum(w * σ² for (w, σ²) in three) ≈ pair_bosons(β, M, 1, 3; κ)[2]
    P = grand_canonical_weights(first(pair_ladder(β, M, 1, 3; κ)), β, μ)
    below(a, w₂, w₃) = (w₂ * mixture_below(two, a) + w₃ * mixture_below(three, a)) / (w₂ + w₃)
    exact = conditional_bins(a -> below(a, P[3], 3 * P[4]), rmax, nbins)
    per_sample = conditional_bins(a -> below(a, P[3], P[4]), rmax, nbins)
    x = reduce(
        hcat, map(1:30) do r
            s = System(HarmonicTrap(1.0), HarmonicInteraction(κ); N = 1, M, β, L, dim = 1, seed = 5000 + r, ensemble = GrandCanonical(μ; capacity))
            moves = (OpenClose(M ÷ 2; weight = 4), AdvanceRecede(3), Swap(4), Reshape(4), Displace(1.0))
            g = PairDistance(s; nbins, rmax)
            thermalise!(s, moves; steps = 20_000)
            measure!(s, moves, (g,); steps = 200_000, every = 10)
            bin_probabilities(g)
        end
    )
    p, F = hotelling(x, exact)
    @info "interacting bosons in a trap, grand-canonical pair distances" F p hotelling(x, per_sample)
    @test p > P_MIN
    @test first(hotelling(x, per_sample)) < P_MIN
end
