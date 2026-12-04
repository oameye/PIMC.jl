# The squared pair action of `PairPotentialInteraction` against exact pair propagators: the
# Mehler kernel of a harmonic pair potential in one to three dimensions and the image
# solution of hard rods in one; the derivative table against a difference of tables; the
# hard core, the range and the boundary checks (docs/derivations.md §19).
using PIMC, Test, Random
include(joinpath(@__DIR__, "..", "helpers", "pair_potentials.jl"))

const λ, τ = 0.5, 0.1
const σ = 2λ * τ

# Random links inside the table, with ends at radii in (rmin, rmax) and an angle whose free
# weight relative to the shortest link between the same radii is at least e^-tmax.
function random_links(rng, dim, rmin, rmax, n; tmax = 20.0)
    links = NTuple{3, Float64}[]
    while length(links) < n
        r, r′ = rmin + (rmax - rmin) * rand(rng), rmin + (rmax - rmin) * rand(rng)
        η = dim == 1 ? rand(rng, (0.0, 1.0)) : rand(rng)
        r * r′ * η^2 / σ > tmax && continue
        push!(links, (r^2, r′^2, (r - r′)^2 + 4r * r′ * η^2))
    end
    return links
end

@testset "Harmonic pair potential against the Mehler kernel, dim = $dim" for dim in 1:3
    κ = 2.0
    U = PIMC.prepare_interaction(PairPotentialInteraction(HarmonicPairPotential(κ); rmax = 2.0, ngrid = 41, nangle = 17), dim, τ, λ)
    err, derr = 0.0, 0.0
    for (rr, rr′, dd) in random_links(Xoshiro(dim), dim, 0.0, 2.0, 4000)
        exact = harmonic_pair_action(κ, λ, τ, dim, rr, rr′, dd)
        ϵ = 1.0e-6 * τ
        dexact = (harmonic_pair_action(κ, λ, τ + ϵ, dim, rr, rr′, dd) - harmonic_pair_action(κ, λ, τ - ϵ, dim, rr, rr′, dd)) / 2ϵ
        err = max(err, abs(PIMC.pair_action(U, rr, rr′, dd, τ, λ) - exact))
        derr = max(derr, abs(PIMC.pair_action_derivative(U, rr, rr′, dd, τ, λ) - dexact))
    end
    @info "harmonic pair action, dim = $dim" err derr
    # measured: 1.7·10⁻⁷, 2.5·10⁻⁶, 1.2·10⁻⁶ in the action; 7·10⁻⁶, 5·10⁻⁴, 3·10⁻⁴ in its derivative
    @test err < 1.0e-5
    @test derr < 2.0e-3
end

@testset "Hard rods against the image solution" begin
    a = 0.3
    U = PIMC.prepare_interaction(PairPotentialInteraction(HardCorePotential(a); rmax = 2.5, ngrid = 50), 1, τ, λ)
    rng = Xoshiro(7)
    for _ in 1:2000
        x, x′ = a + 2.2rand(rng), a + 2.2rand(rng)
        y = (x - a) * (x′ - a) / σ
        @test PIMC.pair_action(U, x^2, x′^2, (x - x′)^2, τ, λ) ≈ log(-expm1(-y)) atol = 1.0e-9
        @test PIMC.pair_action_derivative(U, x^2, x′^2, (x - x′)^2, τ, λ) ≈ -2λ / σ * y / expm1(y) atol = 1.0e-7
        # a link across the rod, and a bead inside it, have zero weight
        @test PIMC.pair_action(U, x^2, x′^2, (x + x′)^2, τ, λ) == -Inf
        @test PIMC.pair_action(U, (a * rand(rng))^2, x′^2, x′^2, τ, λ) == -Inf
    end
    # crossing is forbidden beyond the table as well, so the pairs are not pruned
    @test PIMC.pair_action(U, 3.0^2, 3.0^2, 6.0^2, τ, λ) == -Inf
    @test PIMC.pair_action(U, 3.0^2, 3.2^2, 0.2^2, τ, λ) == 0.0
    @test PIMC.interaction_range(U) == Inf
end

@testset "The derivative table is the τ-derivative of the action table, dim = $dim" for dim in 1:3
    V = GaussianPairPotential(3.0, 0.4)
    spec = PairPotentialInteraction(V; rmax = 2.0, ngrid = 41, nangle = 17)
    ϵ = 1.0e-3 * τ   # rounding in the difference grows as 1/ϵ, the truncation as ϵ²
    lo, mid, hi = (PIMC.prepare_interaction(spec, dim, t, λ) for t in (τ - ϵ, τ, τ + ϵ))
    err = 0.0
    # Links below t = 10, whose interpolation stencil stays below the angle cutoff t = 20:
    # an entry that crosses the cutoff between τ - ϵ and τ + ϵ switches from the sum to its
    # continuation, a step below 10⁻⁵ that a difference quotient turns into 10⁻⁵/ϵ.
    for (rr, rr′, dd) in random_links(Xoshiro(10 + dim), dim, 0.0, 2.0, 2000; tmax = 10.0)
        fd = (PIMC.pair_action(hi, rr, rr′, dd, τ + ϵ, λ) - PIMC.pair_action(lo, rr, rr′, dd, τ - ϵ, λ)) / 2ϵ
        err = max(err, abs(PIMC.pair_action_derivative(mid, rr, rr′, dd, τ, λ) - fd))
    end
    @info "derivative against a difference of tables, dim = $dim" err
    @test err < 1.0e-5
end

@testset "Repulsion, hard core and range" begin
    U = PIMC.prepare_interaction(PairPotentialInteraction(HardCorePotential(0.5); rmax = 2.0, ngrid = 40), 3, τ, λ)
    @test PIMC.interaction_range(U) == 2.0
    @test PIMC.is_pair_propagator(U)
    @test PIMC.pair_action(U, 0.0, 0.0, 0.0, τ, λ) == -Inf
    @test PIMC.pair_action(U, 0.4^2, 1.0, 0.5, τ, λ) == -Inf
    @test PIMC.pair_action(U, 2.1^2, 0.6^2, 1.0, τ, λ) == 0.0
    @test PIMC.pair_action_derivative(U, 2.1^2, 0.6^2, 1.0, τ, λ) == 0.0
    # a purely repulsive potential lowers the weight of every link it reaches
    rng = Xoshiro(3)
    @test all(PIMC.pair_action(U, rr, rr′, dd, τ, λ) <= 1.0e-9 for (rr, rr′, dd) in random_links(rng, 3, 0.5, 2.0, 2000; tmax = 40.0))
    # the prepared table is shared between systems with its own dimension, τ and λ
    @test PIMC.prepare_interaction(U, 3, τ, λ) === U
    @test_throws ArgumentError PIMC.prepare_interaction(U, 2, τ, λ)
    @test_throws ArgumentError PIMC.prepare_interaction(U, 3, 2τ, λ)
end

# A physical check that does not compare with the package's own action: two hard spheres in a
# trap. The s-wave levels of the relative transfer matrix with the squared action and the
# primitive trap action converge as τ² to the exact levels, so the extrapolation of τ and τ/2
# removes the leading error. Measured: the two lowest levels are off by -9.2e-4 and -1.9e-3
# at τ = 0.1, by -2.3e-4 and -4.7e-4 at τ = 0.05, and by -4e-6 after the extrapolation.
@testset "Hard spheres in a trap: s-wave spectrum extrapolated in τ" begin
    a = 0.5
    exact = hard_sphere_trap_levels(a; n = 3000)[1:2]
    levels = map((0.1, 0.05)) do t
        U = PIMC.prepare_interaction(PairPotentialInteraction(HardCorePotential(a); rmax = a + 6sqrt(t)), 3, t, λ)
        swave_transfer_levels(U, t; a, R = 8.0, n = 150, ny = 200)[1:2]
    end
    @test all(abs.(levels[1] .- exact) .< 3.0e-3)
    @test all(abs.(levels[2] .- exact) .< abs.(levels[1] .- exact) ./ 3)
    @test (4levels[2] .- levels[1]) ./ 3 ≈ exact atol = 3.0e-5
end

@testset "The helium potential" begin
    V = AzizPotential()
    # the minimum -ε at r_m and the zero near 2.64 Å of HFDHE2
    @test PIMC.pair_potential(V, 2.9673) ≈ -10.8 rtol = 1.0e-3
    @test PIMC.pair_potential(V, 2.9673 * 0.999) > PIMC.pair_potential(V, 2.9673)
    @test PIMC.pair_potential(V, 2.9673 * 1.001) > PIMC.pair_potential(V, 2.9673)
    @test PIMC.pair_potential(V, 2.63) > 0 > PIMC.pair_potential(V, 2.65)
    @test PIMC.pair_potential(V, 0.0) ≈ 10.8 * 0.5448504e6
    @test PIMC.core_radius(V) == 0.0
end

@testset "Boundary checks" begin
    V = GaussianPairPotential(1.0, 0.5)
    @test_throws ArgumentError PairPotentialInteraction(V; rmax = 0.0)
    @test_throws ArgumentError PairPotentialInteraction(V; rmax = Inf)
    @test_throws ArgumentError PairPotentialInteraction(V; rmax = 2.0, ngrid = 5)
    @test_throws ArgumentError PairPotentialInteraction(V; rmax = 2.0, nangle = 3)
    @test_throws ArgumentError PairPotentialInteraction(V; rmax = 2.0, nsquare = -1)
    @test_throws ArgumentError PairPotentialInteraction(HardCorePotential(1.0); rmax = 1.0)
    spec = PairPotentialInteraction(V; rmax = 2.0, ngrid = 20)
    @test_throws ArgumentError PIMC.prepare_interaction(spec, 4, τ, λ)
    @test_throws ArgumentError PIMC.prepare_interaction(spec, 2, -τ, λ)
    @test_throws ArgumentError PIMC.prepare_interaction(PairPotentialInteraction(GaussianPairPotential(NaN, 0.5); rmax = 2.0, ngrid = 20), 1, τ, λ)
    # the range must lie below half the box, and the box must hold a pair propagator
    @test_throws ArgumentError System(NoPotential(), spec; N = 2, M = 10, β = 1.0, L = 3.9, dim = 1, λ)
    @test_throws ArgumentError System(NoPotential(), PairPotentialInteraction(V; rmax = 0.5, ngrid = 20); N = 2, M = 3, β = 3.0, L = 7.9, dim = 1, λ)
end
