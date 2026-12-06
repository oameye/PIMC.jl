# The end regrowth of the one-body density matrix under the Takahashi-Imada action with a
# pair potential (docs/derivations.md §17). A candidate end is a bead of its slice, so its
# weight carries the squared forces of that slice, with the force it exerts on the other
# particles. The regrown estimate is unbiased for every weight that is the conditional
# one, so it agrees with the histogram of the stored ends, which carries no weights: a
# candidate weighed without the force term moves it away. The time step is large, so that the
# force term is of the order of the potential term.
using PIMC, Test
include(joinpath(@__DIR__, "..", "helpers", "replicas.jl"))

@testset "End regrowth of the one-body density matrix, total force" begin
    β, M, L, d, κ, mbar, nbins = 8.0, 4, 12.0, 2, 3.0, 3, 6
    function difference(seed)
        s = System(HarmonicTrap(1.0), HarmonicInteraction(κ); N = 2, M, β, L, dim = d, action = TakahashiImada(), seed, initial_extent = 2.0)
        moves = (OpenClose(mbar; sector_weight = 0.3), AdvanceRecede(2), Swap(3), Reshape(3), Displace(0.5))
        stored, regrown = OneBodyDensityMatrix(s, moves; nbins, regrowths = 0), OneBodyDensityMatrix(s, moves; nbins, regrowths = 8)
        thermalise!(s, moves; steps = 20_000)
        measure!(s, moves, (stored, regrown); steps = 400_000, every = 2)
        return distribution(stored).mean .- distribution(regrown).mean
    end
    x = replicas(difference, 1:24)
    @info "stored minus regrown n(r), in standard errors" pulls = repr(round.(first(replica_estimates(x)) ./ last(replica_estimates(x)); digits = 2))
    @test vanishes(x)
end
