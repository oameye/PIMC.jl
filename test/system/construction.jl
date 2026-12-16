using PathIntegralMonteCarlo, Test, Random

@testset "Construction" begin
    s = System(OpticalLattice(8.0, lattice_angles(1); scale = 0.5); N = 5, M = 20, β = 1.0, L = 8.0, dim = 2, seed = 1)
    @test nparticles(s) == 5
    @test nslices(s) == 20
    @test all(abs.(positions(s)) .<= 4.0)
    @test size(positions(s)) == (2, 20, 5)

    s1 = System(HarmonicTrap(1.0); N = 2, M = 8, β = 2.0, L = 20.0, dim = 1, seed = 1)
    @test size(positions(s1)) == (1, 8, 2)
    @test timestep(s1) ≈ 0.25

    @test_throws ArgumentError System(HarmonicTrap(1.0); N = 2, M = 2, β = 1.0, L = 2.0)
    @test_throws ArgumentError System(OpticalLattice(1.0, lattice_angles(25)); N = 2, M = 10, β = 1.0, L = 5.0, dim = 3)
end

@testset "The box fits the period of the potential" begin
    sys(V, L) = System(V; N = 2, M = 10, β = 1.0, L, seed = 1)
    # thesis boxes (arXiv:2406.03959, Ch. 5) cut the lattice with a seam
    @test_throws ArgumentError sys(OpticalLattice(-4.0, lattice_angles(25)), 8.0)
    @test_throws ArgumentError sys(OpticalLattice(-4.0, lattice_angles(65)), 10.0)
    @test_throws ArgumentError sys(OpticalLattice(-4.0, lattice_angles(25)), 4.0)
    @test nparticles(sys(OpticalLattice(-4.0, lattice_angles(25)), 10.0)) == 2
    @test nparticles(sys(OpticalLattice(-4.0, lattice_angles(65)), √65)) == 2
    @test nparticles(sys(OpticalLattice(-4.0, lattice_angles(65)), 2√65)) == 2
    @test nparticles(sys(OpticalLattice(-4.0, lattice_angles(1); scale = 0.5), 6.0)) == 2
    # within the tolerance of 10⁻⁸ relative to L, and not beyond it
    @test nparticles(sys(OpticalLattice(-4.0, lattice_angles(25)), 10 * (1 + 1.0e-10))) == 2
    @test_throws ArgumentError sys(OpticalLattice(-4.0, lattice_angles(25)), 10 * (1 + 1.0e-7))
    # no square box fits three beams at 120° or five at 72°
    @test_throws ArgumentError sys(OpticalLattice(-4.0, [2π * k / 3 for k in 0:2]), 4.0)
    @test_throws ArgumentError sys(OpticalLattice(-4.0, [2π * k / 5 for k in 0:4]), 4.0)
    # a potential that is constant along an axis puts no condition on it
    @test nparticles(sys(OpticalLattice(-4.0, [0.0, π]), 1.5)) == 2
end

@testset "The time step or the bead count fixes the discretisation" begin
    s = System(HarmonicTrap(1.0); N = 2, β = 2.0, τ = 0.125, L = 20.0, seed = 1)
    @test nslices(s) == 16
    @test timestep(s) == 0.125
    @test nslices(System(HarmonicTrap(1.0); N = 2, β = 1.0, τ = 0.1, L = 20.0, seed = 1)) == 10
    @test_throws ArgumentError System(HarmonicTrap(1.0); N = 2, β = 2.0, L = 20.0)
    @test_throws ArgumentError System(HarmonicTrap(1.0); N = 2, β = 2.0, M = 16, τ = 0.125, L = 20.0)
    @test_throws ArgumentError System(HarmonicTrap(1.0); N = 2, β = 2.0, τ = 0.3, L = 20.0)
    @test_throws ArgumentError System(HarmonicTrap(1.0); N = 2, β = 2.0, τ = -0.5, L = 20.0)
    @test_throws ArgumentError System(HarmonicTrap(1.0); N = 2, β = 2.0, M = 16, L = 20.0, λ = -1.0)
end

@testset "Worldlines start inside the cloud of a confining potential" begin
    # three cloud sizes plus the spread of a free path is far from the box edge at L = 400
    s = System(HarmonicTrap(1.0); N = 50, M = 8, β = 1.0, L = 400.0, seed = 1)
    @test maximum(abs, positions(s)) < 10
    free = System(NoPotential(); N = 50, M = 8, β = 1.0, L = 400.0, seed = 1)
    @test maximum(abs, positions(free)) > 100
    wide = System(HarmonicTrap(1.0); N = 50, M = 8, β = 1.0, L = 400.0, seed = 1, initial_extent = 200.0)
    @test maximum(abs, positions(wide)) > 100
end

@testset "Seeded construction is reproducible" begin
    a = System(HarmonicTrap(1.0); N = 3, M = 10, β = 1.0, L = 10.0, seed = 7)
    b = System(HarmonicTrap(1.0); N = 3, M = 10, β = 1.0, L = 10.0, seed = 7)
    @test positions(a) == positions(b)
end

@testset "positions is a read-only view that follows the system" begin
    s = System(HarmonicTrap(1.0); N = 3, M = 10, β = 1.0, L = 10.0, seed = 7)
    @test_throws CanonicalIndexError positions(s)[1, 1, 1] = 0.0
    snapshot = copy(positions(s))
    @test snapshot isa Array{Float64, 3} && snapshot == positions(s)
    thermalise!(s, (Displace(1.0), Reshape(4)); steps = 100)
    @test positions(s) != snapshot
end

@testset "permutation is a read-only view that follows the system" begin
    s = System(HarmonicTrap(1.0), HarmonicInteraction(0.5); N = 4, M = 8, β = 4.0, L = 16.0, seed = 3, initial_extent = 1.0)
    @test permutation(s) == 1:4
    @test_throws CanonicalIndexError permutation(s)[1] = 2
    snapshot = copy(permutation(s))
    @test snapshot isa Vector{Int}
    moves = (Displace(0.5), Reshape(4), Permute(4))
    exchanged, bijective = false, true
    for _ in 1:2_000
        measure!(s, moves, (); steps = 10)
        bijective &= sort(permutation(s)) == 1:4
        exchanged |= permutation(s) != snapshot
    end
    @test bijective && exchanged
end

@testset "The seed reproduces the run" begin
    s = System(HarmonicTrap(1.0); N = 3, M = 8, β = 1.0, L = 12.0)
    @test rng_seed(s) isa Int128
    t = System(HarmonicTrap(1.0); N = 3, M = 8, β = 1.0, L = 12.0, seed = rng_seed(s))
    moves = (Displace(0.5), Reshape(3))
    measure!(s, moves, (); steps = 200)
    measure!(t, (Displace(0.5), Reshape(3)), (); steps = 200)
    @test positions(s) == positions(t)
    @test rng_seed(System(HarmonicTrap(1.0); N = 1, M = 8, β = 1.0, L = 12.0, seed = 7)) == 7
    @test rng_seed(System(HarmonicTrap(1.0); N = 1, M = 8, β = 1.0, L = 12.0, seed = -1)) == -1
    @test rng_seed(System(HarmonicTrap(1.0); N = 1, M = 8, β = 1.0, L = 12.0, seed = typemax(UInt64))) == typemax(UInt64)
    @test_throws ArgumentError System(HarmonicTrap(1.0); N = 1, M = 8, β = 1.0, L = 12.0, seed = big(2)^127)
end

@testset "Constructors fix the shapes that unchecked indexing relies on" begin
    @test_throws ArgumentError OpticalLattice(1.0, [1.0], [1.0, 2.0])
    @test_throws BoundsError PathIntegralMonteCarlo.potential(OpticalLattice(1.0, [0.0]), [1.0])
    @test_throws ArgumentError PathIntegralMonteCarlo.ContactPropagator(0.1, 0.5, 0.1, 0.1, 1.0, zeros(3, 2), zeros(3, 2))
    @test_throws ArgumentError PathIntegralMonteCarlo.ContactPropagator(0.1, 0.5, 0.1, 0.1, 1.0, zeros(3, 3), zeros(2, 2))
    @test_throws MethodError PathIntegralMonteCarlo.BinningAccumulator(Float64[], Float64[], Int[], Float64[])
    @test_throws ArgumentError PathIntegralMonteCarlo.levy_bridge!(Xoshiro(1), zeros(2, 1), 1.0, 0.1, 0.5)
end

# The image sums stop at 64 box lengths and span segments of up to β, so a box far narrower
# than the thermal wavelength is refused: L ≥ √(160 λβ)/64, here 0.1398 for λβ = 1/2. The
# bound does not depend on M.
@testset "A box far narrower than the thermal wavelength is refused" begin
    @test_throws ArgumentError System(NoPotential(); N = 1, M = 4, β = 1.0, L = 0.13, dim = 1, seed = 1)
    @test_throws ArgumentError System(NoPotential(); N = 1, M = 64, β = 1.0, L = 0.13, dim = 1, seed = 1)
    @test System(NoPotential(); N = 1, M = 4, β = 1.0, L = 0.15, dim = 1, seed = 1) isa System
    @test System(NoPotential(); N = 1, M = 64, β = 1.0, L = 0.15, dim = 1, seed = 1) isa System
end
