# The winding observable as a function of a configuration: where it vanishes, which moves
# keep it, and how it is read. The exact distributions are compared in
# test/scenarios/free_bosons_periodic.jl.
using PIMC, Test
using PIMC: observe!

# ⟨W²⟩ of the current configuration: the mean of two identical samples
function mean_square_winding(s)
    w = WindingNumber(s)
    observe!(w, s)
    observe!(w, s)
    return estimate(w).mean
end

@testset "A path that never crosses the box has winding number zero" begin
    s = System(HarmonicTrap(1.0); N = 3, M = 8, β = 1.0, L = 16.0, seed = 1, initial_extent = 2.0)
    w = WindingNumber(s)
    measure!(s, (Displace(1.0), Reshape(4), Permute(4)), (w,); steps = 20_000)
    @test estimate(w) == (; mean = 0.0, error = 0.0, effective_samples = 0.0)
    windings, P = distribution(w)
    @test windings == -8:8
    @test P == [x == 0 ? 1.0 : 0.0 for x in windings]
end

@testset "A sample is an integer in a large box and an image average in a small one" begin
    large = System(NoPotential(); N = 2, M = 64, β = 1.0, L = 2.0, dim = 3, seed = 2)
    small = System(NoPotential(); N = 2, M = 4, β = 1.0, L = 2.0, dim = 3, seed = 2)
    thermalise!(large, (Reshape(32), Permute(32)); steps = 2_000)
    thermalise!(small, (Reshape(3), Permute(2)); steps = 2_000)
    @test isinteger(mean_square_winding(large))
    @test !isinteger(mean_square_winding(small))
    w = WindingNumber(small; wmax = 6)
    observe!(w, small)
    windings, P = distribution(w)
    @test sum(P) ≈ 1
    @test count(>(0), P) > 1                    # one configuration, several windings
    @test sum(x^2 * p for (x, p) in zip(windings, P)) ≈ mean_square_winding(small) / 3 rtol = 1.0e-6
end

@testset "Displace translates a cycle and keeps its winding" begin
    for M in (64, 4)                            # nearest image only, and links with images
        s = System(NoPotential(); N = 2, M, β = 1.0, L = 2.0, dim = 3, seed = 2)
        window = max(2, M ÷ 2)
        reached = Set{Float64}()
        for _ in 1:200
            thermalise!(s, (Reshape(window), Permute(window)); steps = 20)
            before = mean_square_winding(s)
            push!(reached, before)
            thermalise!(s, (Displace(1.0),); steps = 20)
            @test mean_square_winding(s) ≈ before rtol = 1.0e-9
        end
        @test length(reached) > 3               # the box is short enough to wind
    end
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

# Every link of this ring has weight in several images (L²/4λτ = 2), so given the beads the
# winding spreads over far more than -wmax..wmax, and partial sums of the link images leave
# any window around it and come back. The distribution on -wmax..wmax is the same whatever
# wmax: no weight is lost on the way. (A window of wmax + 8 lost about 1 % of P(-2) here.)
@testset "The winding distribution does not depend on the window it is reported on" begin
    s = System(NoPotential(); N = 1, M = 256, β = 256.0, L = 2.0, dim = 1, seed = 11)
    moves = (Displace(0.5), Reshape(128))
    thermalise!(s, moves; steps = 2_000)
    narrow, wide = WindingNumber(s; wmax = 2), WindingNumber(s; wmax = 40)
    measure!(s, moves, (narrow, wide); steps = 2_000)
    @test estimate(narrow) == estimate(wide)
    windings, P = distribution(wide)
    @test sum(P) ≈ 1
    @test sum(P[abs.(windings) .> 10]) > 0.1    # beyond wmax + 8 for wmax = 2
    inner = P[abs.(windings) .<= 2]
    @test last(distribution(narrow)) ≈ inner ./ sum(inner) rtol = 1.0e-12
    @test_throws ArgumentError measure!(System(NoPotential(); N = 2, M = 256, β = 256.0, L = 2.0, dim = 1, seed = 11), moves, (narrow,); steps = 10)
end

@testset "WindingSuperfluidFraction is the scaled mean square winding and needs an unconfined system" begin
    for M in (64, 4)                            # nearest image only, and links with images
        s = System(NoPotential(); N = 3, M, β = 1.0, L = 3.0, dim = 3, λ = 0.7, seed = 5)
        window = max(2, M ÷ 2)
        w, f = WindingNumber(s), WindingSuperfluidFraction(s)
        measure!(s, (Displace(1.0), Reshape(window), Permute(window)), (w, f); steps = 50_000)
        scale = 3.0^2 / (2 * 3 * 0.7 * 1.0 * 3)
        @test estimate(w).mean > 0
        @test estimate(f).mean ≈ scale * estimate(w).mean
        @test estimate(f).error ≈ scale * estimate(w).error
    end
    f = WindingSuperfluidFraction(System(NoPotential(); N = 3, M = 16, β = 1.0, L = 3.0, dim = 3, seed = 5))
    trap = System(HarmonicTrap(1.0); N = 3, M = 16, β = 1.0, L = 16.0, dim = 3, seed = 5, initial_extent = 2.0)
    @test_throws ArgumentError WindingSuperfluidFraction(trap)
    @test_throws ArgumentError measure!(trap, (Reshape(12),), (f,); steps = 10)
    flat = System(NoPotential(); N = 3, M = 16, β = 1.0, L = 3.0, seed = 5)
    @test_throws ArgumentError measure!(flat, (Reshape(12),), (f,); steps = 10)
    @test_throws ArgumentError estimate(WindingSuperfluidFraction(flat))
    lattice = System(OpticalLattice(2.0, integer_lattice(1); scale = 0.5); N = 2, M = 16, β = 1.0, L = 4.0, seed = 5)
    @test measure!(lattice, (Reshape(12),), (WindingSuperfluidFraction(lattice),); steps = 100) === lattice
end
