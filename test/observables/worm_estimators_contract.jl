# The contract of the G-sector estimators: the arguments they reject, the shapes of what they
# return, the identities between the momenta sets and the uniform mode.
using PathIntegralMonteCarlo, Test

@testset "Contract of the G-sector estimators" begin
    s = System(NoPotential(); N = 2, M = 8, β = 1.0, L = 3.0, seed = 1)
    moves = (OpenClose(4; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))
    other = (OpenClose(4; sector_weight = 0.3), Reshape(2), Displace(1.0))
    G, n, f = GreensFunction(s, moves), OneBodyDensityMatrix(s, moves), CondensateFraction(s, moves)
    @test_throws ArgumentError distribution(G)
    @test_throws ArgumentError distribution(n)
    @test_throws ArgumentError estimate(f)
    # the estimators divide by the C of their own OpenClose, which the moves must hold
    @test_throws ArgumentError GreensFunction(s, (Displace(1.0), Reshape(2)))
    # the cube |n_a| ≤ nmax of the momentum vectors holds at most 10⁴ of them: nmax ≤ 49 on
    # the square torus, ≤ 4999 on the ring
    @test_throws ArgumentError GreensFunction(s, moves; nmax = -1)
    @test_throws ArgumentError GreensFunction(s, moves; nmax = 1, regrowths = -1)
    @test_throws ArgumentError GreensFunction(s, moves; nmax = 50)
    @test_throws ArgumentError GreensFunction(s, moves; nmax = UInt8(200))
    @test GreensFunction(s, moves; nmax = 49) isa GreensFunction
    # the shells |n|² = 0, 1, 2, 4 of the square torus, and |n|² = 0, 1, 4, 9 of the ring
    Gk, Gs = GreensFunction(s, moves; nmax = 2), GreensFunction(s, moves; nmax = 2, regrowths = 0)
    ring = System(NoPotential(); N = 2, M = 8, β = 1.0, L = 3.0, dim = 1, seed = 1)
    ring_moves = (OpenClose(4; sector_weight = 0.3), Reshape(2), Displace(1.0))
    G1 = GreensFunction(ring, ring_moves; nmax = 3)
    measure!(ring, ring_moves, (G1,); steps = 1_000, every = 1)
    k, t = distribution(G1).axis
    @test k ≈ 2π / 3 .* (0:3) && t ≈ timestep(ring) .* (1:4)
    # a cut-off of any integer type is one number: 201 shells on the ring
    G200 = GreensFunction(ring, ring_moves; nmax = UInt8(200))
    measure!(ring, ring_moves, (G200,); steps = 1_000, every = 1)
    @test size(distribution(G200).mean) == (201, 4) && distribution(G200).axis[1] ≈ 2π / 3 .* (0:200)
    # the estimator reads the head-tail displacement along every axis it was built for
    @test_throws ArgumentError measure!(ring, moves, (G,); steps = 10)
    @test_throws ArgumentError measure!(s, other, (G,); steps = 10)
    @test_throws ArgumentError measure!(s, other, (n,); steps = 10)
    @test_throws ArgumentError measure!(s, other, (f,); steps = 10)
    @test_throws ArgumentError OneBodyDensityMatrix(s, moves; rmax = 2.0)
    @test_throws ArgumentError OneBodyDensityMatrix(s, moves; nbins = 0)
    @test_throws ArgumentError OneBodyDensityMatrix(s, moves; regrowths = -1)
    trapped = System(HarmonicTrap(1.0); N = 2, M = 8, β = 1.0, L = 16.0, seed = 1)
    @test_throws ArgumentError CondensateFraction(trapped, moves)
    @test_throws ArgumentError measure!(trapped, moves, (G,); steps = 10)
    # a worm opened with another largest gap belongs to another extended ensemble
    to_sector!(s, (OpenClose(2; sector_weight = 0.3), Reshape(2)), Sector.G)
    @test_throws ArgumentError measure!(s, moves, (G,); steps = 10)
    to_sector!(s, (OpenClose(2; sector_weight = 0.3), Reshape(2)), Sector.Z)
    # the grid of the stored ends, which the bit-identity checks below compare with Gs
    Gg = GreensFunction(s, moves, MomentumGrid(); nmax = 2, regrowths = 0)
    measure!(s, moves, (G, Gk, Gs, Gg, n, f); steps = 1_000, every = 1)
    (k, t), values = distribution(G)
    @test k == [0.0] && t ≈ timestep(s) .* (1:4) && size(values) == (1, 4)
    e = distribution(Gk)
    @test e.axis[1] ≈ 2π / 3 .* [0, 1, √2, 2] && e.axis[2] == t
    @test size(e.mean) == size(e.error) == (4, 4)
    # the uniform mode, the first row, does not depend on the ends: without regrowths it has
    # the arithmetic of nmax = 0 to the bit, with them up to the rounding of the normalised
    # weights, whose sum is one to 10⁻¹⁶ per sample
    es = distribution(Gs)
    @test es.mean[1, :] == vec(values) && es.error[1, :] == vec(distribution(G).error)
    @test e.mean[1, :] ≈ vec(values) rtol = 1.0e-12
    @test e.error[1, :] ≈ vec(distribution(G).error) rtol = 1.0e-9
    # the grid resolves every vector of the cube |n_a| ≤ 2, the first component fastest: of the
    # stored ends, as Gs, its centre is the uniform mode to the bit, it is even in n, and its
    # mean over a shell is the value of that shell in Gs
    grid = distribution(Gg)
    @test grid.axis[1] ≈ 2π / 3 .* (-2:2) && grid.axis[2] == e.axis[2]
    @test size(grid.mean) == size(grid.error) == (25, 4)
    image = reshape(grid.mean, 5, 5, :)
    @test image[3, 3, :] == vec(values) && reshape(grid.error, 5, 5, :)[3, 3, :] == vec(distribution(G).error)
    @test image ≈ image[end:-1:1, end:-1:1, :]
    @test (image[4, 3, :] .+ image[2, 3, :] .+ image[3, 4, :] .+ image[3, 2, :]) ./ 4 ≈ es.mean[2, :]
    @test (image[5, 3, :] .+ image[1, 3, :] .+ image[3, 5, :] .+ image[3, 1, :]) ./ 4 ≈ es.mean[4, :]
    # the shells are the default set of momenta, and the set is a parameter of the type
    @test Gk isa GreensFunction{MomentumShells} && Gg isa GreensFunction{MomentumGrid}
    @test typeof(distribution(Gk)) == typeof(grid)
    @test GreensFunction(s, moves, MomentumGrid(); nmax = 49) isa GreensFunction
    @test_throws ArgumentError GreensFunction(s, moves, MomentumGrid(); nmax = 50)
    # 99² vectors at 103 gaps exceed the 10⁶ points of the histogram, and the error names the cut-off
    long = System(NoPotential(); N = 1, M = 104, β = 1.0, L = 3.0, dim = 2, seed = 1)
    @test_throws "nmax = 49" GreensFunction(long, (OpenClose(103; sector_weight = 0.3), Reshape(2)), MomentumGrid(); nmax = 49)
    @test length(distribution(n).axis) == 50
    @test estimate(f).mean > 0
end
