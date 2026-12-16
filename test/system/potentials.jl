using PathIntegralMonteCarlo, Test
using PathIntegralMonteCarlo: potential, virial

@testset "Harmonic trap" begin
    V = HarmonicTrap(2.0)
    @test potential(V, [1.0, 2.0]) ≈ 5.0
    @test virial(V, [1.0, 2.0]) ≈ 10.0
end

@testset "Optical lattices" begin
    for lattice in (lattice_angles(1), lattice_angles(25), lattice_angles(65))
        V = OpticalLattice(3.0, lattice; scale = 0.7)
        @test potential(V, [0.0, 0.0]) ≈ 3.0      # all beams in phase at the origin
    end
    # one beam per Gaussian integer of norm n
    @test length(lattice_angles(1)) == 4
    @test length(lattice_angles(25)) == 12
    @test length(lattice_angles(65)) == 16
    @test sort(lattice_angles(1)) ≈ [-π / 2, 0, π / 2, π]
    @test atan(4, 3) in lattice_angles(25)
    @test_throws ArgumentError lattice_angles(3)
    @test_throws ArgumentError lattice_angles(0)
    # a lattice with a beam at -k for every k is summed over half the beams: same values as
    # the full sum over all beams, here written out for both a paired and an unpaired set
    full(depth, angles, x) = depth * abs2(sum(cis(2π * (sin(a) * x[1] + cos(a) * x[2])) for a in angles)) / length(angles)^2
    x = [0.37, -0.81]
    for angles in (lattice_angles(1), lattice_angles(25), lattice_angles(65), [2π * k / 6 for k in 0:5], [2π * k / 3 for k in 0:2], [0.3, 1.1, 2.9, 4.0])
        V = OpticalLattice(-2.5, angles)
        @test potential(V, x) ≈ full(-2.5, angles, x)
        h = 1.0e-6
        radial = (potential(V, (1 + h) .* x) - potential(V, (1 - h) .* x)) / 2h
        @test virial(V, x) ≈ radial rtol = 1.0e-6
    end
    # which beam sets are recognised as paired, so that the half sum is what the lines above test
    using PathIntegralMonteCarlo: is_inversion_symmetric
    @test all(n -> is_inversion_symmetric(OpticalLattice(1.0, lattice_angles(n); scale = 0.37)), (1, 2, 5, 25, 65, 325))
    @test is_inversion_symmetric(OpticalLattice(1.0, [2π * k / 6 for k in 0:5]))
    @test is_inversion_symmetric(OpticalLattice(1.0, [1.0, -1.0, 0.0, 0.0], [2.0, -2.0, 0.0, 0.0]))
    @test !is_inversion_symmetric(OpticalLattice(1.0, [2π * k / 3 for k in 0:2]))
    @test !is_inversion_symmetric(OpticalLattice(1.0, [0.3, 1.1, 2.9, 4.0]))
    @test !is_inversion_symmetric(OpticalLattice(1.0, [1.0, 1.0, -1.0], [2.0, 2.0, -2.0]))   # odd count
    # opposite only to 5e-13, far beyond rounding: summed in full, not replaced by an exact pair
    @test !is_inversion_symmetric(OpticalLattice(1.0, [1.0, -(1 + 5.0e-13)], [2.0, -2 * (1 + 5.0e-13)]))
    # the constructor copies its wave vectors
    kx, ky = [1.0, 0.5], [0.0, 2.0]
    V = OpticalLattice(1.0, kx, ky)
    before = potential(V, [0.3, 0.2])
    push!(kx, 3.0); push!(ky, 1.0); kx[1] = 7.0
    @test potential(V, [0.3, 0.2]) == before
    hex = OpticalLattice(1.0, [2π * k / 3 for k in 0:2])
    @test potential(hex, [2 / √3, 0.0]) ≈ 1.0
    @test potential(hex, [0.0, 2 / 3]) ≈ 1.0
end

@testset "Lattice periods" begin
    using PathIntegralMonteCarlo: periods
    @test periods(NoPotential()) == Float64[]
    @test periods(HarmonicTrap(1.0)) == Float64[]
    # √n along both axes for the lattices of the Integer Lattice Method, divided by the scale
    @test periods(OpticalLattice(1.0, lattice_angles(1))) ≈ [1, 1]
    @test periods(OpticalLattice(1.0, lattice_angles(1); scale = 0.5)) ≈ [2, 2]
    @test periods(OpticalLattice(1.0, lattice_angles(25))) ≈ [5, 5]
    @test periods(OpticalLattice(1.0, lattice_angles(65))) ≈ [√65, √65]
    # the wave vectors 2π(±1, ±1)/√2 differ by multiples of 2π√2: period 1/√2, not √2
    @test periods(OpticalLattice(1.0, lattice_angles(2))) ≈ [1 / √2, 1 / √2]
    # three beams at 120°: periodic along each axis, with periods in an irrational ratio
    @test periods(OpticalLattice(1.0, [2π * k / 3 for k in 0:2])) ≈ [2 / √3, 2 / 3]
    # five beams at 72°: the components differ by the golden ratio, so no period
    @test periods(OpticalLattice(1.0, [2π * k / 5 for k in 0:4])) == [Inf, Inf]
    # two counter-propagating beams along y: constant along x, cos²(2πy) along y
    @test periods(OpticalLattice(1.0, [0.0, π])) ≈ [0, 0.5] atol = 1.0e-12
    @test periods(OpticalLattice(0.0, lattice_angles(25))) == Float64[]
    for lattice in (lattice_angles(25), lattice_angles(65), [2π * k / 3 for k in 0:2]), d in 1:2
        V = OpticalLattice(1.0, lattice; scale = 0.7)
        p = periods(V)[d]
        e = p .* (1:2 .== d)
        x = [0.37, -1.21]
        @test potential(V, x .+ e) ≈ potential(V, x) atol = 1.0e-10
        @test !isapprox(potential(V, x .+ e ./ 2), potential(V, x); atol = 1.0e-6)
    end
end

@testset "Standing waves" begin
    using PathIntegralMonteCarlo: periods, check_dimension, potential_and_gradient!, hessian!
    eightfold = StandingWaves(2.5, (0:3) .* (π / 4))
    approximant(p, q) = StandingWaves([2.5 => [π, 0], 2.5 => [0, π], 2.5 => π * p / q .* [1, 1], 2.5 => π * p / q .* [1, -1]])
    # V = V₀ Σ cos²(Gₖ·x) with |Gₖ| = π at 0°, 45°, 90° and 135°, written out
    exact(x) = 2.5 * (cos(π * x[2])^2 + cos(π * x[1])^2 + cos(π * (x[1] + x[2]) / √2)^2 + cos(π * (x[1] - x[2]) / √2)^2)
    for x in ([0.0, 0.0], [0.37, -0.81], [2.3, 1.1])
        @test potential(eightfold, x) ≈ exact(x)
    end
    # the eightfold rotation about the origin maps the pattern onto itself
    R = [cos(π / 4) -sin(π / 4); sin(π / 4) cos(π / 4)]
    @test potential(eightfold, R * [0.37, -0.81]) ≈ potential(eightfold, [0.37, -0.81])
    # no interference: the sum of the waves taken one at a time
    x = [0.37, -0.81]
    @test potential(eightfold, x) ≈ sum(a -> potential(StandingWaves(2.5, [a]), x), (0:3) .* (π / 4))
    # angle 0 points along y, and the wave repeats every spacing: cos²(2πy) for spacing 1/2
    @test potential(StandingWaves(1.0, [0.0]; spacing = 0.5), [0.3, 0.25]) ≈ 0.0 atol = 1.0e-15
    @test potential(StandingWaves(1.0, [0.0]; spacing = 0.5), [0.3, 0.5]) ≈ 1.0
    # periods: the quasicrystal has none, an approximant p/q repeats every q/gcd(2p, q)·a
    @test periods(eightfold) == [Inf, Inf]
    @test periods(approximant(12, 17)) ≈ [17, 17]
    @test periods(approximant(29, 41)) ≈ [41, 41]
    @test periods(approximant(14, 20)) ≈ [10, 10]
    @test periods(StandingWaves([1.0 => [π]])) ≈ [1]
    @test periods(StandingWaves([1.0 => [π], 0.5 => [2π / 3]])) ≈ [3]
    @test periods(StandingWaves([1.0 => [π], 0.5 => [π * √2]])) == [Inf]
    @test periods(StandingWaves([1.0 => [π, 0, 0], 1.0 => [0, 0, 2π]])) ≈ [1, 0, 0.5] atol = 1.0e-12
    @test periods(StandingWaves([0.0 => [π, 0]])) == Float64[]
    for (V, d) in ((approximant(12, 17), 1), (approximant(12, 17), 2), (approximant(14, 20), 1))
        p = periods(V)[d]
        e = p .* (1:2 .== d)
        @test potential(V, x .+ e) ≈ potential(V, x) atol = 1.0e-10
        @test !isapprox(potential(V, x .+ e ./ 2), potential(V, x); atol = 1.0e-6)
    end
    # the box must fit the periods
    @test_throws ArgumentError System(eightfold; N = 1, M = 4, β = 1.0, L = 17.0)
    @test_throws ArgumentError System(approximant(12, 17); N = 1, M = 4, β = 1.0, L = 16.0)
    @test nparticles(System(approximant(12, 17); N = 1, M = 4, β = 1.0, L = 17.0)) == 1
    # one, two and three dimensions; gradient and Hessian against central differences
    h = 1.0e-6
    for (V, x) in (
            (StandingWaves([1.0 => [π], -0.5 => [2π / 3]]), [0.31]),
            (eightfold, [0.37, -0.81]),
            (StandingWaves([1.0 => [π, 0.2, 0], 0.7 => [0, π, 1.1], -0.4 => [0.5, 0.5, π]]), [0.3, -0.2, 0.9]),
        )
        dim = length(x)
        check_dimension(V, dim)
        @test_throws ArgumentError check_dimension(V, dim + 1)
        e(i) = h .* (1:dim .== i)
        g, H = fill(NaN, dim), fill(NaN, dim, dim)
        @test potential_and_gradient!(g, V, x) === potential(V, x)
        @test g ≈ [(potential(V, x .+ e(i)) - potential(V, x .- e(i))) / 2h for i in 1:dim] rtol = 1.0e-7
        @test virial(V, x) ≈ sum(x .* g) rtol = 1.0e-12
        gradient_at(y) = (gy = zeros(dim); potential_and_gradient!(gy, V, y); gy)
        @test hessian!(H, V, x) === H
        @test H ≈ stack((gradient_at(x .+ e(b)) .- gradient_at(x .- e(b))) ./ 2h for b in 1:dim) rtol = 1.0e-6
        @test H == H'
    end
    # the constructor copies its wave vectors
    G = [π, 0.0]
    V = StandingWaves([1.0 => G])
    before = potential(V, x)
    G[1] = 7.0
    @test potential(V, x) == before
    # errors at the boundary
    @test_throws ArgumentError StandingWaves(Pair{Float64, Vector{Float64}}[])
    @test_throws ArgumentError StandingWaves([1.0 => [π, 0], 1.0 => [π]])
    @test_throws ArgumentError StandingWaves([1.0 => Float64[]])
    @test_throws ArgumentError StandingWaves([Inf => [π, 0]])
    @test_throws ArgumentError StandingWaves([1.0 => [NaN, 0]])
    @test_throws ArgumentError StandingWaves(1.0, [0.0]; spacing = 0)
end

@testset "Cloud size" begin
    using PathIntegralMonteCarlo: cloud_size
    @test cloud_size(NoPotential(), 0.5, 1.0) == Inf
    @test cloud_size(HarmonicTrap(0.0), 0.5, 1.0) == Inf
    # ⟨x²⟩ = coth(β/2)/2 for ħ = m = ω = 1; the ground-state width at low temperature
    @test cloud_size(HarmonicTrap(1.0), 0.5, 1.0)^2 ≈ coth(0.5) / 2
    @test cloud_size(HarmonicTrap(1.0), 0.5, 100.0)^2 ≈ 0.5
end
