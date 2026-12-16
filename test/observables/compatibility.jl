using PathIntegralMonteCarlo, Test
using PathIntegralMonteCarlo: observe!

system(; N = 2, M = 8, L = 12.0) = System(HarmonicTrap(1.0); N, M, β = 1.0, L, seed = 1, initial_extent = 2.0)

@testset "Measurements reject a system of another shape" begin
    s, moves = system(), (Displace(1.0), Reshape(4))
    @test measure!(s, moves, (Density(s), PairDistance(s), PermutationCycles(s)); steps = 10) === nothing
    @test_throws ArgumentError measure!(system(M = 10), moves, (Density(s),); steps = 10)
    @test_throws ArgumentError measure!(system(L = 10.0), moves, (Density(s),); steps = 10)
    @test_throws ArgumentError measure!(system(N = 3), moves, (PermutationCycles(s),); steps = 10)
    @test_throws ArgumentError measure!(system(N = 1), moves, (PairDistance(s),); steps = 10)
end

@testset "PairDistance arguments are validated" begin
    s = system()
    @test_throws ArgumentError PairDistance(s; nbins = 0)
    @test_throws ArgumentError PairDistance(s; rmax = 0.0)
    @test_throws ArgumentError PairDistance(system(N = 1))
end

@testset "VirialEnergy is checked against the system it measures" begin
    s = system()
    U = ContactInteraction(1.0; rmax = 1.0, ngrid = 16)
    c = System(HarmonicTrap(1.0), U; N = 2, M = 8, β = 1.0, L = 12.0, seed = 1, initial_extent = 2.0)
    @test_throws ArgumentError measure!(c, (Displace(1.0),), (VirialEnergy(s),); steps = 10)
end

@testset "VirialEnergy requires a pair virial at construction" begin
    s = System(HarmonicTrap(1.0), HarmonicInteraction(0.5); N = 2, M = 8, β = 1.0, L = 16.0, seed = 1, initial_extent = 2.0)
    @test VirialEnergy(s) isa VirialEnergy
    c = System(HarmonicTrap(1.0), ContactInteraction(1.0; rmax = 1.0, ngrid = 16); N = 2, M = 8, β = 1.0, L = 16.0, seed = 1, initial_extent = 2.0)
    @test_throws ArgumentError VirialEnergy(c)
end

@testset "A direct observe! on a mismatched system cannot write out of bounds" begin
    d = Density(system(); nbins = 4)
    s3 = System(HarmonicTrap(1.0); N = 2, M = 8, β = 1.0, L = 12.0, dim = 3, seed = 1, initial_extent = 2.0)
    @test_throws BoundsError observe!(d, s3)
    @test_throws BoundsError observe!(PermutationCycles(system()), system(N = 3))
end

@testset "VirialEnergy needs a confining potential" begin
    free = System(NoPotential(); N = 2, M = 8, β = 1.0, L = 12.0, seed = 1)
    @test_throws ArgumentError VirialEnergy(free)
end

# The virial estimator has no boundary term, so the cloud must stay away from the faces of
# the box: six cloud sizes, 0.707 each for k = 1 at β = 8, need L ≥ 8.5.
@testset "VirialEnergy needs a box far larger than the cloud" begin
    @test_throws ArgumentError VirialEnergy(System(HarmonicTrap(1.0); N = 1, M = 8, β = 8.0, L = 8.0, seed = 1))
    @test VirialEnergy(System(HarmonicTrap(1.0); N = 1, M = 8, β = 8.0, L = 9.0, seed = 1)) isa VirialEnergy
end

@testset "Observables are read by name" begin
    s, moves = system(N = 3), (Displace(1.0), Reshape(4), Permute(4))
    obs = (E = ThermodynamicEnergy(s), r = PairDistance(s), cycles = PermutationCycles(s), n = Density(s; nbins = 8))
    @test measure!(s, moves, obs; steps = 2_000) === nothing
    E = estimate(obs.E)
    @test keys(E) == (:mean, :error, :effective_samples)
    @test E.error > 0
    @test 0 < E.effective_samples <= 200      # 2,000 steps, a sample every 10
    mean, error, effective_samples = E
    @test (mean, error, effective_samples) == (E.mean, E.error, E.effective_samples)
    lengths, fractions = distribution(obs.cycles)
    @test lengths == 1:3
    @test sum(fractions) ≈ 1
    r, P = distribution(obs.r)
    @test sum(P) * step(r) ≈ 1
    @test length(distribution(obs.n).mean) == 8^2
    @test 0 <= estimate(obs.cycles).mean <= 1
end

@testset "Results without samples throw" begin
    s = system()
    @test_throws ArgumentError estimate(ThermodynamicEnergy(s))
    @test_throws ArgumentError distribution(Density(s))
    @test_throws ArgumentError distribution(PairDistance(s))
    @test_throws ArgumentError distribution(PermutationCycles(s))
end
