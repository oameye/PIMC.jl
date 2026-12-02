# The winding number as a property of a configuration: where it is defined, which moves can
# change it, and how the observable reads it. The exact distributions are compared in
# test/scenarios/free_bosons_periodic.jl.
using PIMC, Test
using PIMC: observe!

@testset "A path that never crosses the box has winding number zero" begin
    s = System(HarmonicTrap(1.0); N = 3, M = 8, β = 1.0, L = 16.0, seed = 1, initial_extent = 2.0)
    w = WindingNumber(s)
    measure!(s, (Displace(1.0), Reshape(4), Permute(4)), (w,); steps = 20_000)
    @test winding_number(s) == [0, 0]
    @test estimate(w) == (; mean = 0.0, error = 0.0)
    windings, P = distribution(w)
    @test windings == -8:8
    @test P == [x == 0 ? 1.0 : 0.0 for x in windings]
end

@testset "Displace translates a cycle and keeps its winding" begin
    s = System(NoPotential(); N = 2, M = 16, β = 1.0, L = 2.0, dim = 3, seed = 2)
    reached = Set{Vector{Int}}()
    for _ in 1:200
        thermalise!(s, (Reshape(12), Permute(12)); steps = 20)
        W = winding_number(s)
        push!(reached, W)
        thermalise!(s, (Displace(1.0),); steps = 20)
        @test winding_number(s) == W
    end
    @test count(W -> any(!iszero, W), reached) > 3   # the box is short enough to wind
    @test all(W -> length(W) == 3, reached)
end

@testset "The winding number is defined for closed configurations" begin
    s = System(NoPotential(); N = 2, M = 8, β = 1.0, L = 2.0, seed = 3)
    moves = (OpenClose(7), AdvanceRecede(3), Swap(4))
    while sector(s) == Sector.Z
        thermalise!(s, moves; steps = 1)
    end
    @test_throws ArgumentError winding_number(s)
    while sector(s) == Sector.G
        thermalise!(s, moves; steps = 1)
    end
    @test length(winding_number(s)) == 2
end

@testset "WindingNumber is validated and counts only windings up to wmax" begin
    s = System(NoPotential(); N = 1, M = 64, β = 2.0, L = 1.5, dim = 1, seed = 4)
    @test_throws ArgumentError WindingNumber(s; wmax = -1)
    @test_throws ArgumentError distribution(WindingNumber(s))
    @test_throws ArgumentError measure!(System(NoPotential(); N = 1, M = 8, β = 1.0, L = 4.0, seed = 4), (Reshape(4),), (WindingNumber(s),); steps = 10)
    all_windings, none = WindingNumber(s; wmax = 20), WindingNumber(s; wmax = 0)
    measure!(s, (Reshape(32),), (all_windings, none); steps = 50_000)
    # ⟨W²⟩ is near 2λβ/L² = 0.89 for a thermal wavelength above the box, so many samples wind
    @test estimate(none) == estimate(all_windings)
    @test estimate(all_windings).mean > 0.5
    @test distribution(none) == (0:0, [1.0])
    windings, P = distribution(all_windings)
    @test sum(P) ≈ 1
    @test sum(w^2 * p for (w, p) in zip(windings, P)) ≈ estimate(all_windings).mean
end
