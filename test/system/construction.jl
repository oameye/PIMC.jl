using PIMC, Test
include(joinpath(@__DIR__, "..", "helpers", "potentials.jl"))

@testset "Construction" begin
    lattice(r) = 8.0 * normalized_intensity(r, [2π * k / 4 for k in 0:3], 0.5)
    s = System(lattice; dim = 2, M = 100, N = 5, L = 4.0, T = 1.0)
    @test s.N == 5
    @test length(s.world) == 5
    @test all(size(p.r) == (100, 2) for p in s.world)

    s1 = System(r -> 8.0 * sin(π * r[1])^2; dim = 1)
    @test s1.N == 2
end
