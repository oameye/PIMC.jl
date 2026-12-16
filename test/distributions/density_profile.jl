# Density profile of ideal bosons in a 2D harmonic trap against the exact finite-M profile: a
# mixture of Gaussians, one per permutation-cycle length k, with the variance of a ring of
# kM beads and the weight of the cycle recursion. The second moment alone cannot tell this
# mixture from a single Gaussian of the same width; the binned profile can, and the test
# shows that it does.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "distributions.jl"))

# Probability that one coordinate of a bead lies between consecutive `edges`, for each of the
# two coordinates: the 2D histogram summed over the other one. The edges are bin edges of
# the histogram.
function marginal_probabilities(d, edges, N)
    x, n = distribution(d)
    grid = reshape(n, length(x), length(x)) .* (step(x)^2 / N)
    inside(a, b) = [i for i in eachindex(x) if a < x[i] < b]
    return map(1:2) do coordinate
        mass = vec(sum(grid; dims = 3 - coordinate))
        [sum(mass[inside(a, b)]) for (a, b) in zip(edges, edges[2:end])]
    end
end

# The Gaussian with the second moment of the exact profile.
function single_gaussian(edges, β, M, N)
    _, fractions = trapped_boson_cycles(β, M, 2, N)
    σ = sqrt(sum(fractions[k] * cycle_variance(k, β, M) for k in 1:N))
    return [normal_cdf(b, σ) - normal_cdf(a, σ) for (a, b) in zip(edges, edges[2:end])]
end

# Both sets run long enough to rule out the single Gaussian far below the threshold, so that
# the claim does not hinge on the seeds. The worm set needs twice the steps for that power;
# it observes only while the worm is closed.
@testset "Harmonic trap, three bosons: density profile, $name moves" for (name, default_moves, steps) in
    (("canonical", canonical_moves, 500_000), ("worm", worm_moves, 1_000_000))
    β, M, N = 2.0, 8, 3
    edges = -2.5:0.5:2.5        # ten bins; the tails stay out, so no bin is fixed by the others
    exact = trapped_boson_bin_probabilities(edges, β, M, 2, N)
    samples = map(1:40) do r
        s = System(HarmonicTrap(1.0); N, M, β, L = 16.0, dim = 2, λ = 0.5, seed = 1000 + r, initial_extent = 2.0)
        moves = default_moves(s)
        d = Density(s; nbins = 64)
        thermalise!(s, moves; steps = 20_000)
        measure!(s, moves, (d,); steps)
        marginal_probabilities(d, edges, N)
    end
    for coordinate in 1:2
        x = reduce(hcat, getindex.(samples, coordinate))
        p, F = hotelling(x, exact)
        p_gaussian, _ = hotelling(x, single_gaussian(edges, β, M, N))
        @info "density profile, $name moves, coordinate $coordinate" F p p_gaussian
        @test p > P_MIN
        @test p_gaussian < 1.0e-3 * P_MIN     # resolved beyond the second moment
    end
end
