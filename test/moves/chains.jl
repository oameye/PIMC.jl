# The counter-based streams of chains that run side by side (ADR 0084): the known-answer
# vectors of Random123, resumption from a stored counter, the moments of the draws, and the
# standard-library generators drawing as they did before `uniform` and `normal`.
using PIMC, Test, Random
using PIMC: PhiloxStream, philox4x32, uniform, normal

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
