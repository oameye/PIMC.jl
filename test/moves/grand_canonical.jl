# The grand-canonical ensemble through the public API: construction and its validation, the
# particle number and the arrays that follow it, the observables of the particle number and
# the ensemble they need, and the consistency of every cache while OpenClose inserts and
# removes worldlines.
using PathIntegralMonteCarlo, Test

gc_system(N, capacity; μ = 0.0, kwargs...) =
    System(HarmonicTrap(1.0); N, M = 8, β = 1.0, L = 10.0, dim = 1, seed = 1, ensemble = GrandCanonical(μ; capacity), kwargs...)

@testset "Grand-canonical construction" begin
    @test_throws ArgumentError GrandCanonical(Inf; capacity = 4)
    @test_throws ArgumentError GrandCanonical(NaN; capacity = 4)
    @test_throws ArgumentError GrandCanonical(0.0; capacity = 0)
    @test_throws ArgumentError gc_system(5, 4)
    @test_throws ArgumentError gc_system(-1, 4)
    @test_throws ArgumentError System(HarmonicTrap(1.0); N = 0, M = 8, β = 1.0, L = 10.0)
    @test_throws ArgumentError System(HarmonicTrap(1.0); N = 0, M = 8, β = 1.0, L = 10.0, ensemble = Canonical())
    s = gc_system(0, 4)
    @test nparticles(s) == 0
    @test size(positions(s)) == (1, 8, 0)
    @test isempty(permutation(s))
    @test PathIntegralMonteCarlo.check_invariants(s)
    s = gc_system(3, 4)
    @test nparticles(s) == 3 && size(positions(s)) == (1, 8, 3) && sort(permutation(s)) == 1:3
end

@testset "A grand-canonical system is thermalised with OpenClose" begin
    s = gc_system(2, 4)
    @test_throws ArgumentError thermalise!(s, canonical_moves(s); steps = 10)
    thermalise!(s, worm_moves(s); steps = 10)
    # a move alone is one component of the mixture and keeps N
    to_sector!(s, worm_moves(s), Sector.Z)
    N = nparticles(s)
    measure!(s, (Reshape(3), Displace(1.0)), (); steps = 100)
    @test nparticles(s) == N
end

@testset "Observables and the particle number" begin
    s = gc_system(2, 4)
    canonical = System(HarmonicTrap(1.0); N = 2, M = 8, β = 1.0, L = 10.0, dim = 1, seed = 1)
    @test_throws ArgumentError Compressibility(canonical)
    @test_throws ArgumentError measure!(s, worm_moves(s), (ParticleNumber(canonical),); steps = 10)
    # in the canonical ensemble N is fixed: no error, and all the weight on N
    n = ParticleNumber(canonical)
    measure!(canonical, canonical_moves(canonical), (n,); steps = 100)
    @test estimate(n).mean == 2 && estimate(n).error == 0
    @test distribution(n) == (; axis = 0:2, mean = [0.0, 0.0, 1.0], error = [0.0, 0.0, 0.0])
    @test_throws ArgumentError distribution(ParticleNumber(s))
    @test_throws ArgumentError estimate(Compressibility(s))
end

# A large chemical potential fills the system to its capacity and a negative one empties it:
# every number of particles in between is visited, and the caches of the positions, the
# potential, the pair action and the worldline bounds stay consistent throughout.
contact = ContactInteraction(1.0; rmax = 1.5, ngrid = 32)
@testset "N varies within the capacity, $(nameof(typeof(U))), $(nameof(typeof(A)))" for (U, A) in (
        (NoInteraction(), Primitive()), (HarmonicInteraction(1.0), Primitive()), (contact, Primitive()),
        (NoInteraction(), TakahashiImada()), (contact, TakahashiImada()),
    )

    capacity = 5
    visited = falses(capacity + 1)
    for μ in (6.0, -3.0, 1.0)
        s = System(
            HarmonicTrap(1.0), U; N = 2, M = 8, β = 1.0, L = 10.0, dim = 2, action = A, seed = 3,
            ensemble = GrandCanonical(μ; capacity),
        )
        moves = worm_moves(s)
        thermalise!(s, moves; steps = 5_000)
        n = ParticleNumber(s)
        for _ in 1:40
            measure!(s, moves, (n,); steps = 500, every = 1)
            N = nparticles(s)
            @test 0 <= N <= capacity
            @test size(positions(s)) == (2, 8, N)
            @test sort(permutation(s)) == 1:N
            @test PathIntegralMonteCarlo.check_invariants(s)
        end
        N, P = distribution(n)
        visited .|= P .> 0
        μ > 0 && @test sum(N .* P) > 1
    end
    @test all(visited)
end

# AdvanceRecede by whole worldlines splices worldlines into an exchange cycle and cuts them
# out of it, relabelling the stored worldlines: every cache is checked after every step. N
# changes while the worm stays open only through those steps, as Insert and Remove close or
# open it; they make 60 to 70 % of the changes of N here.
@testset "Whole worldlines keep every cache, $(nameof(typeof(U))), $(nameof(typeof(A)))" for (U, A) in (
        (NoInteraction(), Primitive()), (HarmonicInteraction(1.0), Primitive()), (contact, Primitive()),
        (NoInteraction(), TakahashiImada()), (contact, TakahashiImada()), (HarmonicInteraction(1.0), TakahashiImada()),
    )

    s = System(HarmonicTrap(1.0), U; N = 2, M = 8, β = 1.0, L = 10.0, dim = 2, action = A, seed = 4, ensemble = GrandCanonical(2.0; capacity = 6))
    moves = (OpenClose(4; weight = 2), AdvanceRecede(2; weight = 6), Swap(3), Reshape(3), Displace(1.0))
    thermalise!(s, moves; steps = 2_000)
    seen = Set{Int}()
    consistent = true
    changes, open_changes = 0, 0
    for _ in 1:5_000
        N, before = nparticles(s), sector(s)
        measure!(s, moves, (); steps = 1, every = 1)
        push!(seen, nparticles(s))
        if nparticles(s) != N
            changes += 1
            before == sector(s) == Sector.G && (open_changes += 1)
        end
        consistent &= PathIntegralMonteCarlo.check_invariants(s)
    end
    @test consistent
    @test length(seen) >= 3
    @test open_changes >= changes ÷ 4
end

@testset "positions and permutation follow N" begin
    s = gc_system(1, 3; μ = 4.0)
    x, P = positions(s), permutation(s)
    moves = worm_moves(s)
    thermalise!(s, moves; steps = 5_000)
    to_sector!(s, moves, Sector.Z)
    @test size(x, 3) == nparticles(s) == length(P)
end

@testset "positions and permutation are bounded by N, not by the storage" begin
    s = gc_system(1, 4)
    @test_throws BoundsError positions(s)[9]
    @test_throws BoundsError positions(s)[1, 1, 2]
    @test_throws BoundsError permutation(s)[3]
    @test positions(s)[8] == positions(s)[1, 8, 1]
    @test permutation(s)[1] == 1
end
