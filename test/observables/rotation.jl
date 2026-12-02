# The area estimator of the superfluid fraction as a function of the configuration: which
# systems it accepts and how its local profile adds up. Its value is compared with the exact
# rotating trap in test/scenarios/harmonic_trap_rotation.jl.
using PIMC, Test

trap(; N = 3, dim = 2, seed = 6) = System(HarmonicTrap(1.0); N, M = 12, β = 2.0, L = 40.0, dim, seed)

@testset "RotationalSuperfluidFraction needs a confined system in two or more dimensions" begin
    @test_throws ArgumentError RotationalSuperfluidFraction(System(NoPotential(); N = 2, M = 8, β = 1.0, L = 4.0, seed = 1))
    @test_throws ArgumentError RotationalSuperfluidFraction(trap(dim = 1))
    @test_throws ArgumentError RotationalSuperfluidFraction(trap(); nbins = 0)
    @test_throws ArgumentError RotationalSuperfluidFraction(trap(); rmax = 0.0)
    f = RotationalSuperfluidFraction(trap())
    @test_throws ArgumentError estimate(f)
    @test_throws ArgumentError distribution(f)
    free = System(NoPotential(); N = 3, M = 12, β = 2.0, L = 40.0, seed = 6)
    @test_throws ArgumentError measure!(free, (Reshape(6),), (f,); steps = 10)
end

# With one bin every link and bead is counted, so the profile is the sum of the local pieces:
# it reproduces the global fraction exactly when no bead lies beyond rmax.
@testset "The local fraction integrates to the global one in $(dim)D" for dim in (2, 3)
    s = trap(; dim)
    profile = RotationalSuperfluidFraction(s; nbins = 40, rmax = 20.0)
    whole = RotationalSuperfluidFraction(s; nbins = 1, rmax = 20.0)
    measure!(s, canonical_moves(s), (profile, whole); steps = 50_000)
    @test estimate(profile) == estimate(whole)
    @test 0 < estimate(whole).mean < 1
    @test estimate(whole).error > 0
    @test only(last(distribution(whole))) ≈ estimate(whole).mean rtol = 1.0e-10
    r, fraction = distribution(profile)
    @test r ≈ range(0.25; step = 0.5, length = 40)
    @test all(isfinite, fraction)
    @test last(fraction) == 0                    # no bead reaches the last bin
end
