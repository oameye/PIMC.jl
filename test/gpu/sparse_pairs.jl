# Uncached pair evaluation (cache_pairs = false) and linked cell lists on KernelEx:
# matches cache_pairs = true to the bit on HostLoop and KernelAbstractions.CPU(),
# agrees with the exact finite-M energy, and preserves all invariants on writeback.
using PathIntegralMonteCarlo, Test, Adapt, KernelAbstractions
using PathIntegralMonteCarlo: ChainFirst, ChainLast, HostLoop, check_invariants
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))

@testset "cache_pairs = false matches cache_pairs = true on KernelEx(HostLoop())" begin
    for layout in (ChainFirst(), ChainLast())
        ex = KernelEx(HostLoop(); layout)

        # Unpruned harmonic interaction (dense O(N) partner loop, uncached vs cached)
        s_c = System(HarmonicTrap(1.0), HarmonicInteraction(1.5); N = 4, M = 8, β = 1.0, L = 16.0, seed = 31, initial_extent = 2.0, cache_pairs = true)
        s_u = System(HarmonicTrap(1.0), HarmonicInteraction(1.5); N = 4, M = 8, β = 1.0, L = 16.0, seed = 31, initial_extent = 2.0, cache_pairs = false)
        r_c = Replicas(s_c, canonical_moves(s_c); count = 4, executor = ex)
        r_u = Replicas(s_u, canonical_moves(s_u); count = 4, executor = ex)
        thermalise!(r_c; steps = 200, executor = ex)
        thermalise!(r_u; steps = 200, executor = ex)
        o_c = (ThermodynamicEnergy(s_c), VirialEnergy(s_c))
        o_u = (ThermodynamicEnergy(s_u), VirialEnergy(s_u))
        measure!(r_c, o_c; steps = 400, every = 10, executor = ex)
        measure!(r_u, o_u; steps = 400, every = 10, executor = ex)
        @test estimate(o_c[1]) == estimate(o_u[1])
        @test estimate(o_c[2]) == estimate(o_u[2])
        @test replica_error(o_c[1]) == replica_error(o_u[1])
        @test check_invariants(r_u)

        # Short-range contact interaction in a box large enough for active cell lists (ncells >= 4)
        sc_c = System(NoPotential(), ContactInteraction(0.5; rmax = 1.2, ngrid = 16); N = 16, M = 8, β = 1.0, L = 14.0, dim = 2, seed = 32, cache_pairs = true)
        sc_u = System(NoPotential(), ContactInteraction(0.5; rmax = 1.2, ngrid = 16); N = 16, M = 8, β = 1.0, L = 14.0, dim = 2, seed = 32, cache_pairs = false)
        rc_c = Replicas(sc_c, canonical_moves(sc_c); count = 4, executor = ex)
        rc_u = Replicas(sc_u, canonical_moves(sc_u); count = 4, executor = ex)
        thermalise!(rc_c; steps = 200, executor = ex)
        thermalise!(rc_u; steps = 200, executor = ex)
        oc_c = (ThermodynamicEnergy(sc_c), PairDistance(sc_c; rmax = 5.0))
        oc_u = (ThermodynamicEnergy(sc_u), PairDistance(sc_u; rmax = 5.0))
        measure!(rc_c, oc_c; steps = 400, every = 10, executor = ex)
        measure!(rc_u, oc_u; steps = 400, every = 10, executor = ex)
        @test estimate(oc_c[1]) == estimate(oc_u[1])
        @test estimate(oc_c[2]) == estimate(oc_u[2])
        @test replica_error(oc_c[1]) == replica_error(oc_u[1])
        @test check_invariants(rc_u)
    end
end

@testset "KernelAbstractions.CPU() matches HostLoop with cache_pairs = false and CellList" begin
    host_ex = KernelEx(HostLoop(); layout = ChainLast())
    ka_ex = KernelEx(KernelAbstractions.CPU(); layout = ChainLast())

    # Short-range interactions with active cell lists and uncached pairs in 1D, 2D, and 3D
    U_hc = PairPotentialInteraction(HardCorePotential(0.15); rmax = 0.8, ngrid = 16)
    U_ct = ContactInteraction(0.5; rmax = 1.2, ngrid = 16)
    for (dim, N, L, U) in ((1, 16, 20.0, U_hc), (2, 16, 14.0, U_ct), (3, 16, 10.0, U_hc))
        sh = System(NoPotential(), U; N, M = 6, β = 1.0, L, dim, seed = 40 + dim, cache_pairs = false)
        sk = System(NoPotential(), U; N, M = 6, β = 1.0, L, dim, seed = 40 + dim, cache_pairs = false)
        rh = Replicas(sh, canonical_moves(sh); count = 4, executor = host_ex)
        rk = Replicas(sk, canonical_moves(sk); count = 4, executor = ka_ex)
        thermalise!(rh; steps = 100, executor = host_ex)
        thermalise!(rk; steps = 100, executor = ka_ex)
        oh = (ThermodynamicEnergy(sh), PairDistance(sh; rmax = 4.0))
        ok = (ThermodynamicEnergy(sk), PairDistance(sk; rmax = 4.0))
        measure!(rh, oh; steps = 200, every = 10, executor = host_ex)
        measure!(rk, ok; steps = 200, every = 10, executor = ka_ex)
        @test isapprox(estimate(oh[1]).mean, estimate(ok[1]).mean; rtol = 1.0e-10)
        @test isapprox(estimate(oh[2]).mean, estimate(ok[2]).mean; rtol = 1.0e-10)
        @test check_invariants(rh)
        @test check_invariants(rk)
    end

    # Harmonic uncached pairs on KernelAbstractions.CPU()
    sh = System(HarmonicTrap(1.0), HarmonicInteraction(1.0); N = 4, M = 6, β = 1.0, L = 16.0, seed = 50, initial_extent = 2.0, cache_pairs = false)
    sk = System(HarmonicTrap(1.0), HarmonicInteraction(1.0); N = 4, M = 6, β = 1.0, L = 16.0, seed = 50, initial_extent = 2.0, cache_pairs = false)
    rh = Replicas(sh, canonical_moves(sh); count = 4, executor = host_ex)
    rk = Replicas(sk, canonical_moves(sk); count = 4, executor = ka_ex)
    thermalise!(rh; steps = 100, executor = host_ex)
    thermalise!(rk; steps = 100, executor = ka_ex)
    oh = (ThermodynamicEnergy(sh),)
    ok = (ThermodynamicEnergy(sk),)
    measure!(rh, oh; steps = 200, every = 10, executor = host_ex)
    measure!(rk, ok; steps = 200, every = 10, executor = ka_ex)
    @test isapprox(estimate(oh[1]).mean, estimate(ok[1]).mean; rtol = 1.0e-10)
    @test check_invariants(rk)
end

@testset "exact finite-M energy with cache_pairs = false on KernelEx" begin
    s = System(HarmonicTrap(1.0), HarmonicInteraction(2.0); N = 2, M = 10, β = 1.0, L = 16.0, seed = 61, initial_extent = 2.0, cache_pairs = false)
    ex = KernelEx(HostLoop(); layout = ChainLast())
    r = Replicas(s, (Displace(1.0), Reshape(5), Permute(5)); count = 32, executor = ex)
    thermalise!(r; steps = 5_000, executor = ex)
    o = (ThermodynamicEnergy(s),)
    measure!(r, o; steps = 20_000, every = 10, executor = ex)
    exact = exact_energy_2(1.0, 10, 2; κ = 2.0, bosons = true)
    e = estimate(o[1])
    @test abs(e.mean - exact) < 4 * max(e.error, replica_error(o[1]))
    @test check_invariants(r)
end
