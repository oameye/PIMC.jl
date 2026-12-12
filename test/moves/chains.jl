# Chains side by side (docs/derivations.md §21, ADR 0084): the counter-based streams, a chain
# of a batch as a System, independence of the storage layout, resumption, and the energy of a
# batch against the exact finite-M value with shared and with own choices.
using PIMC, Test, Random
using PIMC: Chains, ChainFirst, ChainLast, PhiloxStream, chain, check_invariants, nchains, philox4x32, uniform, normal
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))

@testset "Philox4x32-10 known-answer vectors of Random123" begin
    z = 0x00000000
    @test philox4x32((z, z, z, z), (z, z)) == (0x6627e8d5, 0xe169c58d, 0xbc57ac4c, 0x9b00dbd8)
    f = 0xffffffff
    @test philox4x32((f, f, f, f), (f, f)) == (0x408f276d, 0x41c83b0e, 0xa20bc7c6, 0x6d5451fd)
    @test philox4x32((0x243f6a88, 0x85a308d3, 0x13198a2e, 0x03707344), (0xa4093822, 0x299f31d0)) ==
        (0xd16cfe09, 0x94fdcceb, 0x5001e420, 0x24126ea1)
end

@testset "a stream resumes from its counter" begin
    a = PhiloxStream(0x1234, UInt64(7), Ref(UInt64(0)))
    first_draws = [rand(a) for _ in 1:5]
    later = [rand(a, UInt64) for _ in 1:3]
    b = PhiloxStream(0x1234, UInt64(7), Ref(UInt64(5)))
    @test [rand(b, UInt64) for _ in 1:3] == later
    @test all(x -> 0 <= x < 1, first_draws)
    # another label or key is another stream
    @test rand(PhiloxStream(0x1234, UInt64(8), Ref(UInt64(5))), UInt64) != later[1]
    @test rand(PhiloxStream(0x1235, UInt64(7), Ref(UInt64(5))), UInt64) != later[1]
end

@testset "uniform and normal deviates" begin
    r = PhiloxStream(0x99, UInt64(1), Ref(UInt64(0)))
    n = 200_000
    u = [rand(r) for _ in 1:n]
    x = [randn(r) for _ in 1:n]
    @test abs(sum(u) / n - 0.5) < 5 * sqrt(1 / 12 / n)
    @test abs(sum(x) / n) < 5 / sqrt(n)
    @test abs(sum(abs2, x) / n - 1) < 5 * sqrt(2 / n)
    @test abs(sum(y -> y^4, x) / n - 3) < 5 * sqrt(96 / n)
    @test all(i -> 1 <= rand(r, 1:3) <= 3, 1:100)
end

@testset "uniform and normal are rand and randn of a standard-library generator" begin
    a, b = Xoshiro(3), Xoshiro(3)
    @test [uniform(a) for _ in 1:10] == [rand(b) for _ in 1:10]
    @test [normal(a) for _ in 1:10] == [randn(b) for _ in 1:10]
end

pair_system(seed) = System(HarmonicTrap(1.0), HarmonicInteraction(2.0); N = 2, M = 10, β = 1.0, L = 16.0, seed, initial_extent = 2.0)

@testset "a chain of a batch is a System" begin
    s = pair_system(5)
    b = Chains(s, (Displace(1.0), Reshape(5), Permute(5)), (ThermodynamicEnergy(s),); count = 6)
    @test nchains(b) == 6
    thermalise!(b; steps = 3_000)
    measure!(b; steps = 3_000)
    @test all(c -> check_invariants(chain(b, c)), 1:nchains(b))
    # the chains are different chains
    @test positions(chain(b, 1)) != positions(chain(b, 2))
end

@testset "the storage layout does not change the chains" begin
    s = pair_system(6)
    moves = (Displace(1.0), Reshape(5), Permute(5))
    last = Chains(s, moves, (ThermodynamicEnergy(s),); count = 5, layout = ChainLast())
    first = Chains(s, moves, (ThermodynamicEnergy(s),); count = 5, layout = ChainFirst())
    for b in (last, first)
        thermalise!(b; steps = 2_000)
        measure!(b; steps = 2_000)
    end
    @test all(c -> positions(chain(last, c)) == positions(chain(first, c)), 1:5)
    @test estimate(last, 1) == estimate(first, 1)
end

@testset "measuring in two calls is one call" begin
    s = pair_system(8)
    build() = Chains(s, (Displace(1.0), Reshape(5)), (ThermodynamicEnergy(s),); count = 3)
    one, two = build(), build()
    thermalise!(one; steps = 1_000)
    thermalise!(two; steps = 400)
    thermalise!(two; steps = 600)
    measure!(one; steps = 2_000)
    measure!(two; steps = 1_200)
    measure!(two; steps = 800)
    @test all(c -> positions(chain(one, c)) == positions(chain(two, c)), 1:3)
    @test estimate(one, 1) == estimate(two, 1)
end

@testset "energy of a batch, $(shared ? "shared" : "own") choices" for (shared, seed) in ((true, 21), (false, 22))
    s = pair_system(seed)
    b = Chains(s, (Displace(1.0), Reshape(5)), (ThermodynamicEnergy(s),); count = 32, shared_choices = shared)
    thermalise!(b; steps = 10_000)
    measure!(b; steps = 40_000)
    exact = exact_energy_2(1.0, 10, 2; κ = 2.0, bosons = false)
    e = estimate(b, 1)
    @info "Chains, shared choices = $shared" exact e
    @test agrees(e, exact)
    @test abs(e.mean - exact) < 4 * e.spread_error
end

# Permute dominates: its shared start (n₁, j₀) with the partner drawn by each chain
@testset "energy of three bosons, Permute with shared choices" begin
    s = System(HarmonicTrap(1.0), HarmonicInteraction(1.0); N = 3, M = 12, β = 1.0, L = 16.0, seed = 23, initial_extent = 2.0)
    b = Chains(s, (Displace(1.0), Reshape(4), Permute(4; weight = 10)), (ThermodynamicEnergy(s),); count = 32)
    thermalise!(b; steps = 10_000)
    measure!(b; steps = 40_000)
    exact = exact_3bosons(1.0, 12, 2; κ = 1.0)[1]
    e = estimate(b, 1)
    @info "Chains, three bosons" exact e
    @test agrees(e, exact)
    @test abs(e.mean - exact) < 4 * e.spread_error
end

@testset "what a batch holds" begin
    s = pair_system(9)
    @test_throws ArgumentError Chains(s, (Displace(1.0),), (ThermodynamicEnergy(s),); count = 0)
    @test_throws ArgumentError Chains(s, (Displace(1.0), OpenClose(4)), (ThermodynamicEnergy(s),); count = 2)
    @test_throws ArgumentError Chains(s, (Displace(1.0),), (PairDistance(s),); count = 2)
    g = System(HarmonicTrap(1.0); N = 1, M = 8, β = 1.0, L = 16.0, ensemble = GrandCanonical(0.0; capacity = 3), seed = 1)
    @test_throws ArgumentError Chains(g, (Displace(1.0),), (); count = 2)
end
