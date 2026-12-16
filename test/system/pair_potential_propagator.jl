# The squared pair action of `PairPotentialInteraction` against exact pair propagators: the
# Mehler kernel of a harmonic pair potential and the Bessel propagator of an inverse-square
# one in one to three dimensions, and the image solution of hard rods in one; the table as
# the pair action of V cut off at rmax; the derivative table against a difference of tables;
# the hard core in two and three dimensions against a trap spectrum; the range and the
# boundary checks (docs/derivations.md §20).
using PathIntegralMonteCarlo, Test, Random
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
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

# The table is the pair action of V cut off at rmax, so the links compared with the Mehler
# kernel of the full V lie 1.5 = 4.7√σ inside it, where the cut weighs below e⁻²².
@testset "Harmonic pair potential against the Mehler kernel, dim = $dim" for dim in 1:3
    κ = 2.0
    U = PathIntegralMonteCarlo.prepare_interaction(PairPotentialInteraction(HarmonicPairPotential(κ); rmax = 3.5, ngrid = 71, nangle = 17), dim, τ, λ)
    err, derr = 0.0, 0.0
    for (rr, rr′, dd) in random_links(Xoshiro(dim), dim, 0.0, 2.0, 4000)
        exact = harmonic_pair_action(κ, λ, τ, dim, rr, rr′, dd)
        ϵ = 1.0e-6 * τ
        dexact = (harmonic_pair_action(κ, λ, τ + ϵ, dim, rr, rr′, dd) - harmonic_pair_action(κ, λ, τ - ϵ, dim, rr, rr′, dd)) / 2ϵ
        err = max(err, abs(PathIntegralMonteCarlo.pair_action(U, rr, rr′, dd, τ, λ) - exact))
        derr = max(derr, abs(PathIntegralMonteCarlo.pair_action_derivative(U, rr, rr′, dd, τ, λ) - dexact))
    end
    @info "harmonic pair action, dim = $dim" err derr
    # measured: 1.6·10⁻⁷, 2.7·10⁻⁶, 1.9·10⁻⁶ in the action; 5·10⁻⁶, 5·10⁻⁴, 3·10⁻⁴ in its derivative
    @test err < 1.0e-5
    @test derr < 2.0e-3
end

# A potential that diverges at the origin without a declared core: V is not read there in
# two and three dimensions, and at contact on the line it is Inf. Links whose ends lie
# within 0.5 of the origin are left out, where u falls as ln r and the cubic interpolation
# from the first radius does not follow it, as are links beyond t = 2 in two and three
# dimensions, where u varies faster with the angle than 33 angles resolve.
@testset "Inverse-square pair potential against the Bessel propagator, dim = $dim" for dim in 1:3
    g = 2.0   # ν = 3/2 in one dimension
    U = PathIntegralMonteCarlo.prepare_interaction(PairPotentialInteraction(InverseSquarePotential(g); rmax = 3.5, ngrid = 71, nangle = 33), dim, τ, λ)
    err, derr = 0.0, 0.0
    for (rr, rr′, dd) in random_links(Xoshiro(20 + dim), dim, 0.5, 2.0, 2000; tmax = 2.0)
        exact = inverse_square_pair_action(g, λ, τ, dim, rr, rr′, dd)
        ϵ = 1.0e-6 * τ
        dexact = (inverse_square_pair_action(g, λ, τ + ϵ, dim, rr, rr′, dd) - inverse_square_pair_action(g, λ, τ - ϵ, dim, rr, rr′, dd)) / 2ϵ
        err = max(err, abs(PathIntegralMonteCarlo.pair_action(U, rr, rr′, dd, τ, λ) - exact))
        derr = max(derr, abs(PathIntegralMonteCarlo.pair_action_derivative(U, rr, rr′, dd, τ, λ) - dexact))
    end
    @info "inverse-square pair action, dim = $dim" err derr
    # measured: 4.2·10⁻⁵, 4.8·10⁻⁵, 4.7·10⁻⁵ in the action; 2.2·10⁻⁴, 6.7·10⁻⁴, 2.2·10⁻⁴ in its derivative
    @test err < 3.0e-4
    @test derr < 3.0e-3
    if dim == 1
        # the propagator vanishes at contact, which reads the floor of the table
        @test PathIntegralMonteCarlo.pair_action(U, 0.0, 0.25, 0.25, τ, λ) == -25
        # contact is impenetrable in the continuum; a crossing link weighs e⁻¹⁰ of a free
        # one at 10 squarings, less by 2^(-3/2) with every further one
        @test PathIntegralMonteCarlo.pair_action(U, 0.25, 0.25, 1.0, τ, λ) < -10
    end
end

@testset "Lennard-Jones potential without a declared core" begin
    V = LennardJonesPotential()
    for dim in 2:3
        U = PathIntegralMonteCarlo.prepare_interaction(PairPotentialInteraction(V; rmax = 2.5, ngrid = 40, nangle = 16, nsquare = 6), dim, 0.05, λ)
        @test isfinite(PathIntegralMonteCarlo.pair_action(U, 1.2^2, 1.2^2, 0.0, 0.05, λ))
        @test PathIntegralMonteCarlo.pair_action(U, 0.5^2, 0.5^2, 0.0, 0.05, λ) < -24   # a deep overlap: the floor of the table
    end
    # on the line V is read at contact, where this form is NaN
    @test_throws ArgumentError PathIntegralMonteCarlo.prepare_interaction(PairPotentialInteraction(V; rmax = 2.5, ngrid = 40), 1, 0.05, λ)
end

# The cut potential tabulated further out, so that its jump at rmax falls between grid
# points, gives the same table inside rmax; the full V does not. The line and the radial grid.
@testset "The table is the pair action of V cut off at rmax, dim = $dim" for dim in (1, 3)
    V = HarmonicPairPotential(2.0)
    U = PathIntegralMonteCarlo.prepare_interaction(PairPotentialInteraction(V; rmax = 2.0, ngrid = 41, nangle = 17), dim, τ, λ)
    cut = PathIntegralMonteCarlo.prepare_interaction(PairPotentialInteraction(CutPairPotential(V, 2.0); rmax = 3.0, ngrid = 63, nangle = 17), dim, τ, λ)
    err, derr, full = 0.0, 0.0, 0.0
    # links up to 1.8, below the kink of the cut action at 2.0 that the wider table interpolates across
    for (rr, rr′, dd) in random_links(Xoshiro(30 + dim), dim, 0.0, 1.8, 2000)
        err = max(err, abs(PathIntegralMonteCarlo.pair_action(U, rr, rr′, dd, τ, λ) - PathIntegralMonteCarlo.pair_action(cut, rr, rr′, dd, τ, λ)))
        derr = max(derr, abs(PathIntegralMonteCarlo.pair_action_derivative(U, rr, rr′, dd, τ, λ) - PathIntegralMonteCarlo.pair_action_derivative(cut, rr, rr′, dd, τ, λ)))
        full = max(full, abs(PathIntegralMonteCarlo.pair_action(U, rr, rr′, dd, τ, λ) - harmonic_pair_action(2.0, λ, τ, dim, rr, rr′, dd)))
    end
    @info "table against the cut potential, dim = $dim" err derr full
    # measured: 4.6·10⁻⁵ and 4.5·10⁻⁵ in the action, 1.6·10⁻⁴ and 1.6·10⁻³ in its derivative;
    # 0.05 from the full V
    @test err < 3.0e-4
    @test derr < 5.0e-3
    @test full > 0.02
end

@testset "Hard rods against the image solution" begin
    a = 0.3
    U = PathIntegralMonteCarlo.prepare_interaction(PairPotentialInteraction(HardCorePotential(a); rmax = 2.5, ngrid = 50), 1, τ, λ)
    rng = Xoshiro(7)
    for _ in 1:2000
        x, x′ = a + 2.2rand(rng), a + 2.2rand(rng)
        y = (x - a) * (x′ - a) / σ
        @test PathIntegralMonteCarlo.pair_action(U, x^2, x′^2, (x - x′)^2, τ, λ) ≈ log(-expm1(-y)) atol = 1.0e-9
        @test PathIntegralMonteCarlo.pair_action_derivative(U, x^2, x′^2, (x - x′)^2, τ, λ) ≈ -2λ / σ * y / expm1(y) atol = 1.0e-7
        # a link across the rod, and a bead inside it, have zero weight
        @test PathIntegralMonteCarlo.pair_action(U, x^2, x′^2, (x + x′)^2, τ, λ) == -Inf
        @test PathIntegralMonteCarlo.pair_action(U, (a * rand(rng))^2, x′^2, x′^2, τ, λ) == -Inf
    end
    # crossing is forbidden beyond the table as well, so the pairs are not pruned
    @test PathIntegralMonteCarlo.pair_action(U, 3.0^2, 3.0^2, 6.0^2, τ, λ) == -Inf
    @test PathIntegralMonteCarlo.pair_action(U, 3.0^2, 3.2^2, 0.2^2, τ, λ) == 0.0
    @test PathIntegralMonteCarlo.interaction_range(U) == Inf
end

@testset "The derivative table is the τ-derivative of the action table, dim = $dim" for dim in 1:3
    V = GaussianPairPotential(3.0, 0.4)
    spec = PairPotentialInteraction(V; rmax = 2.0, ngrid = 41, nangle = 17)
    ϵ = 1.0e-3 * τ   # rounding in the difference grows as 1/ϵ, the truncation as ϵ²
    lo, mid, hi = (PathIntegralMonteCarlo.prepare_interaction(spec, dim, t, λ) for t in (τ - ϵ, τ, τ + ϵ))
    err = 0.0
    # Links below t = 10, whose interpolation stencil stays below the angle cutoff t = 20:
    # an entry that crosses the cutoff between τ - ϵ and τ + ϵ switches from the sum to its
    # continuation, a step below 10⁻⁵ that a difference quotient turns into 10⁻⁵/ϵ.
    for (rr, rr′, dd) in random_links(Xoshiro(10 + dim), dim, 0.0, 2.0, 2000; tmax = 10.0)
        fd = (PathIntegralMonteCarlo.pair_action(hi, rr, rr′, dd, τ + ϵ, λ) - PathIntegralMonteCarlo.pair_action(lo, rr, rr′, dd, τ - ϵ, λ)) / 2ϵ
        err = max(err, abs(PathIntegralMonteCarlo.pair_action_derivative(mid, rr, rr′, dd, τ, λ) - fd))
    end
    @info "derivative against a difference of tables, dim = $dim" err
    @test err < 1.0e-5
end

# This helium link sits on an angular node at t = 20, which crosses the angle cutoff as τ
# changes: the blend keeps the action and its τ-derivative continuous there (ADR 0078).
@testset "The action derivative is continuous at the angle cutoff" begin
    λhe, nangle, ngrid = 6.0596, 32, 100
    η = 25 / (nangle - 1)
    r = 50 * 6.0 / (ngrid - 1)
    τhe = r^2 * η^2 / (40λhe)   # t = r²η²/(2λτ) = 20
    ϵ = 1.0e-3 * τhe
    dd = 4r^2 * η^2
    spec = PairPotentialInteraction(AzizPotential(); rmax = 6.0, ngrid, nangle, nsquare = 10)
    lo, mid, hi = (PathIntegralMonteCarlo.prepare_interaction(spec, 3, t, λhe) for t in (τhe - ϵ, τhe, τhe + ϵ))
    args = (r^2, r^2, dd)
    derivative = PathIntegralMonteCarlo.pair_action_derivative(mid, args..., τhe, λhe)
    difference = (PathIntegralMonteCarlo.pair_action(hi, args..., τhe + ϵ, λhe) - PathIntegralMonteCarlo.pair_action(lo, args..., τhe - ϵ, λhe)) / 2ϵ
    @test isapprox(derivative, difference; atol = 0.1)
end

@testset "Repulsion, hard core and range" begin
    U = PathIntegralMonteCarlo.prepare_interaction(PairPotentialInteraction(HardCorePotential(0.5); rmax = 2.0, ngrid = 40), 3, τ, λ)
    @test PathIntegralMonteCarlo.interaction_range(U) == 2.0
    @test PathIntegralMonteCarlo.is_exact_propagator(U)
    @test PathIntegralMonteCarlo.pair_action(U, 0.0, 0.0, 0.0, τ, λ) == -Inf
    @test PathIntegralMonteCarlo.pair_action(U, 0.4^2, 1.0, 0.5, τ, λ) == -Inf
    @test PathIntegralMonteCarlo.pair_action(U, 2.1^2, 0.6^2, 1.0, τ, λ) == 0.0
    @test PathIntegralMonteCarlo.pair_action_derivative(U, 2.1^2, 0.6^2, 1.0, τ, λ) == 0.0
    # a purely repulsive potential lowers the weight of every link it reaches
    rng = Xoshiro(3)
    @test all(PathIntegralMonteCarlo.pair_action(U, rr, rr′, dd, τ, λ) <= 1.0e-9 for (rr, rr′, dd) in random_links(rng, 3, 0.5, 2.0, 2000; tmax = 40.0))
    # the prepared table is shared between systems with its own dimension, τ and λ
    @test PathIntegralMonteCarlo.prepare_interaction(U, 3, τ, λ) === U
    @test_throws ArgumentError PathIntegralMonteCarlo.prepare_interaction(U, 2, τ, λ)
    @test_throws ArgumentError PathIntegralMonteCarlo.prepare_interaction(U, 3, 2τ, λ)
end

# Free closed paths of a degenerate gas are wider than the spacing and overlap a core of
# comparable size with certainty; straight worldlines at random points place it.
@testset "A dense degenerate hard-sphere gas starts, N = $N, na³ = 0.1, β = $β" for (N, β, M) in ((64, 1.0, 10), (128, 4.0, 40))
    a = 0.5
    U = PathIntegralMonteCarlo.prepare_interaction(PairPotentialInteraction(HardCorePotential(a); rmax = 1.5, ngrid = 24, nangle = 12, nsquare = 6), 3, τ, λ)
    s = System(NoPotential(), U; N, M, β, L = (N * a^3 / 0.1)^(1 / 3), λ, dim = 3, seed = 1)
    @test PathIntegralMonteCarlo.check_invariants(s)
    thermalise!(s, canonical_moves(s); steps = 200)
    @test PathIntegralMonteCarlo.check_invariants(s)
end

@testset "A start of zero weight throws" begin
    # eight spheres of diameter 2 do not fit in an extent of half a diameter
    big = PairPotentialInteraction(HardCorePotential(2.0); rmax = 3.0, ngrid = 12, nangle = 8, nsquare = 4)
    @test_throws ArgumentError System(NoPotential(), big; N = 8, M = 8, β = 1.0, L = 16.0, λ, dim = 3, seed = 1, initial_extent = 0.5)
end

# A physical check that does not compare with the package's own action: two hard spheres
# (disks in two dimensions) in a trap. The s-wave levels of the relative transfer matrix with
# the squared action and the primitive trap action converge as τ² to the exact levels, so the
# extrapolation of τ and τ/2 removes the leading error. Measured: the two lowest levels are
# off by -9.2e-4 and -1.9e-3 at τ = 0.1, by -2.3e-4 and -4.7e-4 at τ = 0.05, and by -4e-6
# after the extrapolation in three dimensions; by -8.9e-4 and -1.9e-3, -2.2e-4 and -4.7e-4,
# and -2.6e-6 and -2.5e-6 in two.
@testset "Hard cores in a trap: s-wave spectrum extrapolated in τ, dim = $dim" for dim in 2:3
    a = 0.5
    exact = hard_core_trap_levels(a; dim, n = 1000)[1:2]
    levels = map((0.1, 0.05)) do t
        U = PathIntegralMonteCarlo.prepare_interaction(PairPotentialInteraction(HardCorePotential(a); rmax = a + 6sqrt(t)), dim, t, λ)
        swave_transfer_levels(U, t; dim, a, R = 8.0, n = 100, ny = 200)[1:2]
    end
    @test all(abs.(levels[1] .- exact) .< 3.0e-3)
    @test all(abs.(levels[2] .- exact) .< abs.(levels[1] .- exact) ./ 3)
    @test (4levels[2] .- levels[1]) ./ 3 ≈ exact atol = 3.0e-5
end

@testset "The helium potential" begin
    V = AzizPotential()
    # the minimum -ε at r_m and the zero near 2.64 Å of HFDHE2
    @test PathIntegralMonteCarlo.pair_potential(V, 2.9673) ≈ -10.8 rtol = 1.0e-3
    @test PathIntegralMonteCarlo.pair_potential(V, 2.9673 * 0.999) > PathIntegralMonteCarlo.pair_potential(V, 2.9673)
    @test PathIntegralMonteCarlo.pair_potential(V, 2.9673 * 1.001) > PathIntegralMonteCarlo.pair_potential(V, 2.9673)
    @test PathIntegralMonteCarlo.pair_potential(V, 2.63) > 0 > PathIntegralMonteCarlo.pair_potential(V, 2.65)
    @test PathIntegralMonteCarlo.pair_potential(V, 0.0) ≈ 10.8 * 0.5448504e6
    @test PathIntegralMonteCarlo.core_radius(V) == 0.0
end

@testset "Boundary checks" begin
    V = GaussianPairPotential(1.0, 0.5)
    @test_throws ArgumentError PairPotentialInteraction(V; rmax = 0.0)
    @test_throws ArgumentError PairPotentialInteraction(V; rmax = Inf)
    @test_throws ArgumentError PairPotentialInteraction(V; rmax = 2.0, ngrid = 5)
    @test_throws ArgumentError PairPotentialInteraction(V; rmax = 2.0, nangle = 3)
    @test_throws ArgumentError PairPotentialInteraction(V; rmax = 2.0, nsquare = -1)
    @test_throws ArgumentError PairPotentialInteraction(V; rmax = 2.0, nsquare = 21)
    @test_throws ArgumentError PairPotentialInteraction(HardCorePotential(1.0); rmax = 1.0)
    @test_throws ArgumentError HardCorePotential(0.0)
    @test_throws ArgumentError HardCorePotential(Inf)
    @test PathIntegralMonteCarlo.core_radius(HardCorePotential(0.5)) == 0.5 && PathIntegralMonteCarlo.pair_potential(HardCorePotential(0.5), 0.7) == 0.0
    spec = PairPotentialInteraction(V; rmax = 2.0, ngrid = 20)
    @test_throws ArgumentError PathIntegralMonteCarlo.prepare_interaction(spec, 4, τ, λ)
    @test_throws ArgumentError PathIntegralMonteCarlo.prepare_interaction(spec, 2, -τ, λ)
    @test_throws ArgumentError PathIntegralMonteCarlo.prepare_interaction(PairPotentialInteraction(GaussianPairPotential(NaN, 0.5); rmax = 2.0, ngrid = 20), 1, τ, λ)
    # the range must lie below half the box, and the box must hold a pair propagator
    @test_throws ArgumentError System(NoPotential(), spec; N = 2, M = 10, β = 1.0, L = 3.9, dim = 1, λ)
    @test_throws ArgumentError System(NoPotential(), PairPotentialInteraction(V; rmax = 0.5, ngrid = 20); N = 2, M = 3, β = 3.0, L = 7.9, dim = 1, λ)
    # On the line a core forbids crossing, so its pairs are not pruned, but the potential
    # still ends at rmax below L/2, and the core takes 2a from the free length of a pair, which
    # must reach 8√σ = 2.53 at τ = 0.1: the first box fails only the range (L - 2a = 3.3), the
    # second only the free length (L - 2a = 2.0, rmax < L/2), the third neither.
    core(a, rmax) = PairPotentialInteraction(HardCorePotential(a); rmax, ngrid = 20)
    @test_throws ArgumentError System(NoPotential(), core(0.3, 2.0); N = 2, M = 10, β = 1.0, L = 3.9, dim = 1, λ, seed = 1)
    @test_throws ArgumentError System(NoPotential(), core(0.5, 1.0); N = 2, M = 10, β = 1.0, L = 3.0, dim = 1, λ, seed = 1)
    @test System(NoPotential(), core(0.5, 1.0); N = 2, M = 10, β = 1.0, L = 3.6, dim = 1, λ, seed = 1) isa System
    # eight cores of radius 0.5 do not fit in order at the spacing 0.45 of the default extent,
    # and the error names the length the core takes, as for rods
    crowded = @test_throws ArgumentError System(NoPotential(), core(0.5, 1.0); N = 8, M = 10, β = 1.0, L = 3.6, dim = 1, λ, seed = 1)
    @test occursin("rods of length 0.5", sprint(showerror, crowded.value))
    # in three dimensions the bound is on L alone: L - 2a = 1.6 is below 8√σ, and L just
    # above it is accepted
    @test_throws ArgumentError System(NoPotential(), core(0.5, 1.2); N = 2, M = 10, β = 1.0, L = 2.5, dim = 3, λ, seed = 1)
    @test System(NoPotential(), core(0.5, 1.2); N = 2, M = 10, β = 1.0, L = 2.6, dim = 3, λ, seed = 1) isa System
end
