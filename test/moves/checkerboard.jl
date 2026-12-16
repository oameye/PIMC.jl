# Checkerboard spatial domain decomposition (CheckerboardEx) on HostLoop:
# argument and boundary validation, and exact finite-M harmonic-trap stationarity.
# (KernelAbstractions.CPU() parity is in gpu_smoke.jl and test/gpu/checkerboard.jl.)
using PIMC, Test
using PIMC: HostLoop, check_invariants
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))

@testset "CheckerboardEx argument and boundary validation" begin
    for bad in (-2, -1, 1, 2, 3, 5, 7)
        @test_throws ArgumentError CheckerboardEx(HostLoop(); ncells = bad)
    end
    @test_throws ArgumentError CheckerboardEx(HostLoop(); worldline_sweeps = -1)
    @test_throws ArgumentError CheckerboardEx(HostLoop(); permute_sweeps = -1)
    @test_throws ArgumentError CheckerboardEx(HostLoop(); permute_slices = -1)

    for good in (0, 4, 6, 8, 16)
        @test CheckerboardEx(HostLoop(); ncells = good) isa CheckerboardEx
    end
    @test CheckerboardEx(HostLoop(); permute_sweeps = 1, permute_slices = 2) isa CheckerboardEx

    ex = CheckerboardEx(HostLoop())

    # Infinite-range interaction is rejected
    s_harm = System(HarmonicTrap(1.0), HarmonicInteraction(1.0); N = 4, M = 6, β = 1.0, L = 12.0, seed = 1, cache_pairs = false)
    r_harm = Replicas(s_harm, (Displace(0.5), Reshape(2)); count = 1, executor = ex)
    @test_throws ArgumentError thermalise!(r_harm; steps = 2, executor = ex)

    # TakahashiImada is rejected
    U_c = ContactInteraction(0.5; rmax = 1.2, ngrid = 16)
    s_ti = System(NoPotential(), U_c; N = 4, M = 6, β = 1.0, L = 10.0, dim = 2, action = TakahashiImada(), seed = 2, cache_pairs = false)
    r_ti = Replicas(s_ti, (Displace(0.5), Reshape(2)); count = 1, executor = ex)
    @test_throws ArgumentError thermalise!(r_ti; steps = 2, executor = ex)

    # GrandCanonical is rejected
    s_gc = System(NoPotential(), U_c; N = 4, M = 6, β = 1.0, L = 10.0, dim = 2, ensemble = GrandCanonical(0.0; capacity = 12), seed = 3, cache_pairs = false)
    r_gc = Replicas(s_gc, worm_moves(s_gc); count = 1, executor = ex)
    @test_throws ArgumentError thermalise!(r_gc; steps = 2, executor = ex)

    # Box too small for 4 cells of width > r_cut
    s_small = System(NoPotential(), U_c; N = 4, M = 6, β = 1.0, L = 4.0, dim = 2, seed = 4, cache_pairs = false)
    r_small = Replicas(s_small, (Displace(0.5), Reshape(2)); count = 1, executor = ex)
    @test_throws ArgumentError thermalise!(r_small; steps = 2, executor = ex)

    # Explicit ncells too fine (L / ncells <= r_cut)
    s_ok = System(NoPotential(), U_c; N = 8, M = 6, β = 1.0, L = 10.0, dim = 2, seed = 5, cache_pairs = false)
    r_ok = Replicas(s_ok, (Displace(0.5), Reshape(2)); count = 1, executor = ex)
    @test_throws ArgumentError thermalise!(r_ok; steps = 2, executor = CheckerboardEx(HostLoop(); ncells = 10))

    # Explicit permute_slices >= M is rejected
    @test_throws ArgumentError thermalise!(r_ok; steps = 2, executor = CheckerboardEx(HostLoop(); permute_sweeps = 1, permute_slices = 6))
end

@testset "CheckerboardEx(HostLoop()) exact finite-M harmonic trap" begin
    ex = CheckerboardEx(HostLoop(); ncells = 4, worldline_sweeps = 1)
    s = System(HarmonicTrap(1.0), NoInteraction(); N = 3, M = 8, β = 1.0, L = 16.0, dim = 2, seed = 201, initial_extent = 1.5, cache_pairs = false)
    r = Replicas(s, (Displace(0.6), Reshape(4)); count = 8, executor = ex)
    thermalise!(r; steps = 200, executor = ex)
    o = (ThermodynamicEnergy(s),)
    measure!(r, o; steps = 800, every = 2, executor = ex)
    exact_ho = 3 * exact_energy_1(1.0, 8, 2)
    e = estimate(o[1])
    @test abs(e.mean - exact_ho) < 4 * max(e.error, replica_error(o[1]))
    @test check_invariants(r)
end
