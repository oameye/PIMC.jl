# Projection of the finite-M one-body density matrix onto smooth oscillator states in a 3D
# trap, including the finite-box overlap in the generalized eigenproblem.
using PathIntegralMonteCarlo, Test
using LinearAlgebra: I, Symmetric, dot, eigvals, norm
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "worm_references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "region_matrix.jl"))

function oscillator_values(x, a, nmax)
    values = Matrix{Float64}(undef, length(x), nmax + 1)
    for (i, coordinate) in enumerate(x)
        z = coordinate / a
        h0, h1 = 1.0, 2z
        values[i, 1] = exp(-z^2 / 2) / sqrt(sqrt(π) * a)
        nmax == 0 && continue
        values[i, 2] = h1 * values[i, 1] / sqrt(2)
        for n in 2:nmax
            h0, h1 = h1, 2z * h1 - 2(n - 1) * h0
            values[i, n + 1] = h1 * values[i, 1] / sqrt(2.0^n * factorial(n))
        end
    end
    return values
end

@testset "Oscillator basis in a 3D trap" begin
    β, M, L, λ, a, nmax = 1.0, 4, 3.0, 0.5, 1.0, 1
    basis = OscillatorBasis(; length = a, nmax)
    @test_throws ArgumentError OscillatorBasis(; length = 0.0, nmax)
    @test_throws ArgumentError OscillatorBasis(; length = Inf, nmax)
    @test_throws ArgumentError OscillatorBasis(; length = a, nmax = 11)
    s2 = System(NoPotential(); N = 1, M, β, L, λ, dim = 2, seed = 1)
    moves2 = (OpenClose(M - 1), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))
    @test_throws ArgumentError RegionDensityMatrix(s2, moves2, basis)

    x = range(-L / 2 + L / 960; step = L / 480, length = 480)
    U = oscillator_values(x, a, nmax)
    S1 = (L / 480) .* (U' * U)
    S = reduce(kron, fill(S1, 3))
    exact = region_matrix_reference(y -> y^2 / 2, β, M, L, λ, 1, 3, (y, _) -> oscillator_values(y, a, nmax); n = 240)
    fraction = last(eigvals(Symmetric(exact), Symmetric(S)))
    @test minimum(eigvals(Symmetric(S))) > 0
    @test norm(S - Matrix{Float64}(I, size(S)...)) > 1.0e-5

    build(seed) = System(HarmonicTrap(1.0); N = 1, M, β, L, λ, dim = 3, seed)
    moves(s) = (OpenClose(M - 1; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))
    rows = region_replicas(build, moves, (s, mv) -> (RegionDensityMatrix(s, mv, basis),), 67_000 .+ (1:24); steps = 500_000)
    K = size(exact, 1)
    P = length(upper(exact))
    μ, σ = replica_estimates(rows[:, 1:(P + 1)])
    @test vanishes(rows[:, 1:P], upper(exact))
    @test agrees((μ[end], σ[end]), fraction)
    χ² = sum(abs2, (rows[:, P + 1] .- fraction) ./ rows[:, P + 2]) / size(rows, 1)
    @test 0.25 < χ² < 2.5

    s = build(67_100)
    mv = moves(s)
    observable = RegionDensityMatrix(s, mv, basis)
    measure!(s, mv, (observable,); steps = 20_000, every = 1)
    result = distribution(observable)
    @test keys(result) == (:axis, :mean, :error, :overlap)
    axis, mean, error, overlap = result
    @test axis == result.axis && mean == result.mean && error == result.error && overlap == result.overlap
    orbital = natural_orbital(observable)
    @test result.overlap ≈ S atol = 2.0e-5
    @test size(result.mean) == (K, K)
    @test dot(orbital.orbital, result.overlap * orbital.orbital) ≈ 1
end
