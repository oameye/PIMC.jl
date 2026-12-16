# The area estimator of the superfluid fraction as a function of the configuration: which
# systems it accepts and how its local profile adds up. Its value is compared with the exact
# rotating trap in test/scenarios/harmonic_trap_rotation.jl.
using PathIntegralMonteCarlo, Test

struct AnisotropicTrap <: PathIntegralMonteCarlo.AbstractPotential end
PathIntegralMonteCarlo.potential(::AnisotropicTrap, x::AbstractVector{Float64}) = x[1]^2 + 0.5x[2]^2
PathIntegralMonteCarlo.virial(::AnisotropicTrap, x::AbstractVector{Float64}) = 2x[1]^2 + x[2]^2
PathIntegralMonteCarlo.is_confining(::AnisotropicTrap) = true
PathIntegralMonteCarlo.cloud_size(::AnisotropicTrap, λ::Float64, β::Float64) = PathIntegralMonteCarlo.cloud_size(HarmonicTrap(1.0), λ, β)

struct OffCenterTrap <: PathIntegralMonteCarlo.AbstractPotential end
PathIntegralMonteCarlo.potential(::OffCenterTrap, x::AbstractVector{Float64}) = 0.5 * ((x[1] - 0.2)^2 + x[2]^2)
PathIntegralMonteCarlo.virial(::OffCenterTrap, x::AbstractVector{Float64}) = x[1] * (x[1] - 0.2) + x[2]^2
PathIntegralMonteCarlo.is_confining(::OffCenterTrap) = true
PathIntegralMonteCarlo.cloud_size(::OffCenterTrap, λ::Float64, β::Float64) = PathIntegralMonteCarlo.cloud_size(HarmonicTrap(1.0), λ, β)

trap(; N = 3, dim = 2, seed = 6) = System(HarmonicTrap(1.0); N, M = 12, β = 2.0, L = 40.0, dim, seed)

@testset "RotationalSuperfluidFraction needs a confined system in two or more dimensions" begin
    @test_throws ArgumentError RotationalSuperfluidFraction(System(NoPotential(); N = 2, M = 8, β = 1.0, L = 4.0, seed = 1))
    @test_throws ArgumentError RotationalSuperfluidFraction(trap(dim = 1))
    for V in (AnisotropicTrap(), OffCenterTrap())
        s = System(V; N = 1, M = 8, β = 1.0, L = 40.0, seed = 1)
        @test_throws ArgumentError RotationalSuperfluidFraction(s)
    end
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
    @test 0 < estimate(whole).mean < 1
    @test estimate(whole).error > 0
    @test keys(estimate(whole)) == (:mean, :error, :effective_samples)
    @test 0 < estimate(whole).effective_samples <= 50_000 / 10
    @test only(distribution(whole).mean) ≈ estimate(whole).mean rtol = 1.0e-10
    r, fraction = distribution(profile)
    @test r ≈ range(0.25; step = 0.5, length = 40)
    @test all(isfinite, fraction)
    @test last(fraction) == 0                    # no bead reaches the last bin
end

# The estimator is derived for a trap in free space. When the cloud is far from the box
# edges no link has image weight and no bead wraps, so the box does not enter the chain or
# the estimate; when the cloud reaches the edges the sampled system is a lattice of traps
# and the estimate is not the fraction of the trap (docs/derivations.md §15), so the
# constructor refuses a half side below six cloud sizes.
@testset "The rotational fraction needs a box far larger than the cloud" begin
    include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
    exact = first(trapped_bosons_rotation(1.0, 10, 2, 1))
    function fraction(L)
        s = System(HarmonicTrap(1.0); N = 1, M = 10, β = 1.0, L, seed = 51, initial_extent = 2.0)
        f = RotationalSuperfluidFraction(s)
        thermalise!(s, (Displace(1.0), Reshape(5)); steps = 20_000)
        measure!(s, (Displace(1.0), Reshape(5)), (f,); steps = 500_000)
        return estimate(f)
    end
    large = fraction(400.0)
    @test fraction(13.0) == large
    @test agrees(large, exact)
    # a box the cloud reaches is refused: six cloud sizes of 1.04 need L ≥ 12.48
    small = System(HarmonicTrap(1.0); N = 1, M = 10, β = 1.0, L = 12.4, seed = 51)
    @test_throws ArgumentError RotationalSuperfluidFraction(small)
    @test RotationalSuperfluidFraction(System(HarmonicTrap(1.0); N = 1, M = 10, β = 1.0, L = 12.5, seed = 51)) isa RotationalSuperfluidFraction
end
