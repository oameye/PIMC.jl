using PIMC, Test
using PIMC: potential, virial

@testset "Harmonic trap" begin
    V = HarmonicTrap(2.0)
    @test potential(V, [1.0, 2.0]) ≈ 5.0
    @test virial(V, [1.0, 2.0]) ≈ 10.0
end

@testset "Optical lattices" begin
    for lattice in (integer_lattice(1), integer_lattice(25), integer_lattice(65))
        V = OpticalLattice(3.0, lattice; scale = 0.7)
        @test potential(V, [0.0, 0.0]) ≈ 3.0      # all beams in phase at the origin
    end
    # one beam per Gaussian integer of norm n
    @test length(integer_lattice(1)) == 4
    @test length(integer_lattice(25)) == 12
    @test length(integer_lattice(65)) == 16
    @test sort(integer_lattice(1)) ≈ [-π / 2, 0, π / 2, π]
    @test atan(4, 3) in integer_lattice(25)
    @test_throws ArgumentError integer_lattice(3)
    @test_throws ArgumentError integer_lattice(0)
    # a lattice with a beam at -k for every k is summed over half the beams: same values as
    # the full sum over all beams, here written out for both a paired and an unpaired set
    full(depth, angles, x) = depth * abs2(sum(cis(2π * (sin(a) * x[1] + cos(a) * x[2])) for a in angles)) / length(angles)^2
    x = [0.37, -0.81]
    for angles in (integer_lattice(1), integer_lattice(25), integer_lattice(65), [2π * k / 6 for k in 0:5], [2π * k / 3 for k in 0:2], [0.3, 1.1, 2.9, 4.0])
        V = OpticalLattice(-2.5, angles)
        @test potential(V, x) ≈ full(-2.5, angles, x)
        h = 1.0e-6
        radial = (potential(V, (1 + h) .* x) - potential(V, (1 - h) .* x)) / 2h
        @test virial(V, x) ≈ radial rtol = 1.0e-6
    end
    # which beam sets are recognised as paired, so that the half sum is what the lines above test
    using PIMC: inversion_symmetric
    @test all(n -> inversion_symmetric(OpticalLattice(1.0, integer_lattice(n); scale = 0.37)), (1, 2, 5, 25, 65, 325))
    @test inversion_symmetric(OpticalLattice(1.0, [2π * k / 6 for k in 0:5]))
    @test inversion_symmetric(OpticalLattice(1.0, [1.0, -1.0, 0.0, 0.0], [2.0, -2.0, 0.0, 0.0]))
    @test !inversion_symmetric(OpticalLattice(1.0, [2π * k / 3 for k in 0:2]))
    @test !inversion_symmetric(OpticalLattice(1.0, [0.3, 1.1, 2.9, 4.0]))
    @test !inversion_symmetric(OpticalLattice(1.0, [1.0, 1.0, -1.0], [2.0, 2.0, -2.0]))   # odd count
    # opposite only to 5e-13, far beyond rounding: summed in full, not replaced by an exact pair
    @test !inversion_symmetric(OpticalLattice(1.0, [1.0, -(1 + 5.0e-13)], [2.0, -2 * (1 + 5.0e-13)]))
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

@testset "Cloud size" begin
    using PIMC: cloud_size
    @test cloud_size(NoPotential(), 0.5, 1.0) == Inf
    @test cloud_size(HarmonicTrap(0.0), 0.5, 1.0) == Inf
    # ⟨x²⟩ = coth(β/2)/2 for ħ = m = ω = 1; the ground-state width at low temperature
    @test cloud_size(HarmonicTrap(1.0), 0.5, 1.0)^2 ≈ coth(0.5) / 2
    @test cloud_size(HarmonicTrap(1.0), 0.5, 100.0)^2 ≈ 0.5
end
