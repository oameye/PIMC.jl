# tune_chemical_potential!: free bosons on a ring, where the exact ⟨N⟩(μ) of the ensemble cut
# off at the capacity follows from the canonical partition functions (helpers/references.jl)
# at every M. From a wrong start the tuned μ gives the target ⟨N⟩ within its statistical error,
# and the start does not.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))

const β, M, d, λ, capacity, L = 1.0, 8, 1, 0.5, 8, 3.0
const Z, E = ideal_boson_ladder(k -> free_cycle(k, β, L, λ).z^d, k -> d * free_cycle(k, β, L, λ).energy, capacity)
exact(μ) = grand_canonical_moments(Z, E, β, μ; V = L^d)

function exact_μ(target)
    lo, hi = -20.0, 20.0
    for _ in 1:80
        mid = (lo + hi) / 2
        exact(mid).N < target ? (lo = mid) : (hi = mid)
    end
    return (lo + hi) / 2
end

build(μ, seed) = System(NoPotential(); N = 1, M, β, L, dim = d, λ, seed, ensemble = GrandCanonical(μ; capacity))
moves(s) = (OpenClose(nslices(s) ÷ 2; weight = 4), AdvanceRecede(3), Swap(4), Reshape(4), Displace(1.0))

@testset "Target particle number from a wrong chemical potential" begin
    target = 3.0
    μ_exact = exact_μ(target)
    for (μ_start, seed) in ((-3.0, 1), (2.0, 2))
        s = build(μ_start, seed)
        mv = moves(s)
        @test chemical_potential(s) == μ_start
        μ = tune_chemical_potential!(s, mv; target, steps = 200_000)
        @test μ == chemical_potential(s)
        # the tuned μ is frozen in measurement, and ⟨N⟩ there reaches the target within its error
        n = ParticleNumber(s)
        thermalise!(s, mv; steps = 20_000)
        measure!(s, mv, (n,); steps = 400_000)
        @test chemical_potential(s) == μ
        N = estimate(n)
        σ = N.error
        @test abs(N.mean - exact(μ).N) < 4σ
        @test abs(exact(μ).N - target) < 4σ
        @test abs(μ - μ_exact) < 4σ / exact(μ).variance / β
        # the start is far from the target in the same units
        @test abs(exact(μ_start).N - target) > 6σ
    end
end

@testset "tune_chemical_potential! contract" begin
    s = build(0.0, 3)
    mv = moves(s)
    @test_throws ArgumentError tune_chemical_potential!(s, mv; target = 0.0, steps = 1000)
    @test_throws ArgumentError tune_chemical_potential!(s, mv; target = Float64(capacity), steps = 1000)
    @test_throws ArgumentError tune_chemical_potential!(s, mv; target = 2.0, steps = 10)
    @test_throws ArgumentError tune_chemical_potential!(s, mv; target = 2.0, steps = 1000, tolerance = 0.0)
    @test_throws ArgumentError tune_chemical_potential!(s, mv; target = 2.0, steps = 1000, max_rounds = 0)
    @test_throws ErrorException tune_chemical_potential!(s, mv; target = 2.0, steps = 1000, max_rounds = 1, tolerance = 1.0e-9)
    c = System(NoPotential(); N = 2, M, β, L, dim = d, λ, seed = 1)
    @test_throws ArgumentError tune_chemical_potential!(c, canonical_moves(c); target = 2.0, steps = 1000)
    @test_throws ArgumentError chemical_potential(c)
    # a system owns its μ: one ensemble value shared by two systems stays independent
    e = GrandCanonical(-1.0; capacity)
    a = System(NoPotential(); N = 1, M, β, L, dim = d, λ, seed = 1, ensemble = e)
    b = System(NoPotential(); N = 1, M, β, L, dim = d, λ, seed = 1, ensemble = e)
    tune_chemical_potential!(a, moves(a); target = 2.0, steps = 200_000)
    @test chemical_potential(b) == -1.0
    # reproducible from the seed
    tuned(seed) = (s = build(-1.0, seed); tune_chemical_potential!(s, moves(s); target = 2.0, steps = 200_000))
    @test tuned(5) == tuned(5)
end
