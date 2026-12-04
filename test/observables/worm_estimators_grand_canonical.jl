# G-sector estimators in the grand-canonical ensemble (docs/derivations.md §12.8): the
# Green's function G(k, gτ) is the average Σₙ P(n) Gₙ(k, gτ) of the canonical ones over the
# distribution of the particle number, here at |n| ≤ 2 with the end regrowth at k ≠ 0, and the condensate fraction and the one-body density
# matrix are ratios to the mean particle number, Σₙ P(n) Gₙ(τ)/Σₙ P(n) n and
# Σₙ P(n) n nₙ(r)/Σₙ P(n) n. The canonical finite-M references of free bosons on a ring
# (test/helpers/worm_references.jl) are weighted with P(n) ∝ e^{βμn} Zₙ up to the capacity.
#
# On the free ring Close is bounded (§12.5), so the spread of independent replicas is an
# error bar.
using PIMC, Test
include(joinpath(@__DIR__, "..", "helpers", "worm_references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "replicas.jl"))

# At μ = 0 P(n) is close to uniform on 0..4; at μ = -1 it falls by about e per particle, so
# the weights of the canonical terms, and the share of empty configurations, change.
@testset "Green's function, condensate fraction and density matrix of free bosons on a ring, grand-canonical, μ = $μ" for (μ, base) in
    ((0.0, 40_000), (-1.0, 41_000))
    β, M, L, λ, capacity, nbins = 1.0, 4, 2.5, 0.5, 4, 10
    mbar = M - 1
    x = replicas(base .+ (1:24)) do seed
        s = System(NoPotential(); N = 1, M, β, L, λ, dim = 1, seed, ensemble = GrandCanonical(μ; capacity))
        moves = (OpenClose(mbar; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))
        thermalise!(s, moves; steps = 20_000)
        G, f, n = GreensFunction(s, moves; nmax = 2), CondensateFraction(s, moves), OneBodyDensityMatrix(s, moves; nbins)
        measure!(s, moves, (G, f, n); steps = 400_000, every = 5)
        vcat(vec(distribution(G).mean), estimate(f).mean, distribution(n).mean)
    end

    Z = canonical_partition_functions(k -> free_closed_cycle(k, β, L, λ), capacity)
    P = [exp(β * μ * k) * Z[k + 1] for k in 0:capacity]
    P ./= sum(P)
    N = sum(P[k + 1] * k for k in 0:capacity)
    G = sum(P[k + 1] * vec(free_greens_function(β, M, L, λ, 1, k; mbar, nmax = 2)) for k in 1:capacity)
    n = sum(P[k + 1] * k * free_ring_density_matrix(β, M, L, λ, k; nbins, rmax = L / 2) for k in 1:capacity) / N
    exact = vcat(G, G[1] / N, n)

    pulls = (replica_estimates(x)[1] .- exact) ./ replica_estimates(x)[2]
    @info "grand-canonical G-sector estimators, μ = $μ" exact = repr(round.(exact; sigdigits = 4)) pulls = repr(round.(pulls; digits = 2))
    # tens of columns, each a mean over 24 replicas: five errors, as in `vanishes`
    @test vanishes(x, exact)
end
