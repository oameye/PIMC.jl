using PathIntegralMonteCarlo, Test

@testset "Density integrates to the particle number" begin
    s = System(OpticalLattice(4.0, lattice_angles(1)); N = 3, M = 10, β = 1.0, L = 4.0, seed = 1)
    moves = (Displace(1.0), Reshape(4))
    thermalise!(s, moves; steps = 1_000)
    d = Density(s; nbins = 40)
    measure!(s, moves, (d,); steps = 5_000)
    x, n = distribution(d)
    @test length(x) == 40
    @test length(n) == 40^2
    @test sum(n) * step(x)^2 ≈ 3
    @test first(x) ≈ -2.0 + step(x) / 2
end

@testset "Harmonic trap density has the exact second moment" begin
    include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
    s = System(HarmonicTrap(1.0); N = 1, M = 10, β = 1.0, L = 16.0, dim = 1, seed = 2)
    moves = (Displace(1.0), Reshape(5))
    thermalise!(s, moves; steps = 10_000)
    d = Density(s; nbins = 800)
    measure!(s, moves, (d,); steps = 200_000)
    x, n = distribution(d)
    second = sum(n .* x .^ 2) * step(x)
    @test second ≈ mode_x2(periodic(10), 0.1, 1.0, 10, 1.0) rtol = 0.03
end
