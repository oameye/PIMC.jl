# Tests for EventChainDisplace: construction, boundary validation, state_io round-trip,
# Replicas/Chains(HostLoop()) integration, CellList and cache_pairs invariants, and exact
# finite-M stationarity with EventChainDisplace dominating the chain (including bosonic
# exchange cycles, 2D/3D hard-core bosons, 2D ContactInteraction, and 3D bulk He-4).

using PIMC
using Test

@testset "EventChainDisplace: construction, validation, state_io, and Replicas/Chains" begin
    @test_throws ArgumentError EventChainDisplace(0.0)
    @test_throws ArgumentError EventChainDisplace(-1.0)
    @test_throws ArgumentError EventChainDisplace(Inf)
    @test_throws ArgumentError EventChainDisplace(NaN)
    @test_throws ArgumentError EventChainDisplace(1.0; weight = 0.0)

    m = EventChainDisplace(2.5; weight = 3.0)
    @test move_size(m) == 2.5
    @test PIMC.is_applicable(m, Sector.Z)
    @test !PIMC.is_applicable(m, Sector.G)

    # Boundary validation: requires NoPotential() and Primitive()
    s_trap = System(HarmonicTrap(1.0), HarmonicInteraction(1.0); dim = 2, N = 2, M = 4, β = 1.0, L = 8.0, seed = 1)
    @test_throws ArgumentError thermalise!(s_trap, (EventChainDisplace(1.0), Reshape(2)); steps = 10)
    @test_throws ArgumentError measure!(s_trap, (EventChainDisplace(1.0), Reshape(2)), (ThermodynamicEnergy(s_trap),); steps = 10)

    s_ti = System(NoPotential(), HarmonicInteraction(1.0); dim = 2, N = 2, M = 4, β = 1.0, L = 8.0, action = TakahashiImada(), seed = 1)
    @test_throws ArgumentError thermalise!(s_ti, (EventChainDisplace(1.0), Reshape(2)); steps = 10)

    # Rejection-free acceptance rate == 1.0 and state_io round-trip
    s_io = System(NoPotential(), HarmonicInteraction(1.0); dim = 2, N = 3, M = 4, β = 1.0, L = 6.0, seed = 7)
    moves_io = (EventChainDisplace(2.0; weight = 4), Reshape(2))
    thermalise!(s_io, moves_io; steps = 100)
    @test PIMC.check_invariants(s_io)
    @test attempts(moves_io[1]) > 0
    @test acceptance_rate(moves_io[1]) == 1.0

    buf = IOBuffer()
    write_state(buf, s_io, moves_io)
    seekstart(buf)
    s_io2 = System(NoPotential(), HarmonicInteraction(1.0); dim = 2, N = 3, M = 4, β = 1.0, L = 6.0, seed = 99)
    moves_io2 = (EventChainDisplace(2.0; weight = 4), Reshape(2))
    read_state!(buf, s_io2, moves_io2)
    @test positions(s_io2) == positions(s_io)
    @test attempts(moves_io2[1]) == attempts(moves_io[1])
    @test acceptance_rate(moves_io2[1]) == 1.0
    @test PIMC.check_invariants(s_io2)

    # Mismatched chain_length rejected on read_state!
    seekstart(buf)
    @test_throws ArgumentError read_state!(buf, s_io2, (EventChainDisplace(1.5; weight = 4), Reshape(2)))

    # Replicas + Chains (KernelEx(HostLoop())) compatibility
    ex = KernelEx(PIMC.HostLoop())
    s_r = System(NoPotential(), HarmonicInteraction(1.0); dim = 2, N = 3, M = 4, β = 1.0, L = 6.0, seed = 11, cache_pairs = false)
    r = Replicas(s_r, (EventChainDisplace(2.0; weight = 4), Reshape(2), Permute(2)); count = 2, executor = ex)
    thermalise!(r; steps = 100, executor = ex)
    obs = (E = ThermodynamicEnergy(s_r), R = PairDistance(s_r))
    measure!(r, obs; steps = 200, every = 10, executor = ex)
    @test isfinite(estimate(obs.E).mean)
    @test isfinite(estimate(obs.R).mean)
end

function verify_stationarity(make_sys, chain_length; steps = 40_000, therm = 6_000, every = 10, with_permute = true, check_virial = false)
    s_ref = make_sys(101)
    m_ref = with_permute ?
        (Displace(0.8; weight = 8), Reshape(2; weight = 1), Permute(2; weight = 1)) :
        (Displace(0.8; weight = 8), Reshape(2; weight = 2))
    thermalise!(s_ref, m_ref; steps = therm)
    o_ref = check_virial ?
        (E = ThermodynamicEnergy(s_ref), Ev = CentroidVirialEnergy(s_ref), R = PairDistance(s_ref)) :
        (E = ThermodynamicEnergy(s_ref), R = PairDistance(s_ref))
    measure!(s_ref, m_ref, o_ref; steps, every)

    s_ec = make_sys(202)
    m_ec = with_permute ?
        (EventChainDisplace(chain_length; weight = 8), Reshape(2; weight = 1), Permute(2; weight = 1)) :
        (EventChainDisplace(chain_length; weight = 8), Reshape(2; weight = 2))
    thermalise!(s_ec, m_ec; steps = therm)
    o_ec = check_virial ?
        (E = ThermodynamicEnergy(s_ec), Ev = CentroidVirialEnergy(s_ec), R = PairDistance(s_ec)) :
        (E = ThermodynamicEnergy(s_ec), R = PairDistance(s_ec))
    measure!(s_ec, m_ec, o_ec; steps, every)

    @test PIMC.check_invariants(s_ec)
    @test acceptance_rate(m_ec[1]) == 1.0
    for k in keys(o_ref)
        er = estimate(o_ref[k])
        ee = estimate(o_ec[k])
        z = abs(er.mean - ee.mean) / hypot(er.error, ee.error)
        @test z < 3.5
    end
    return
end

@testset "EventChainDisplace: exact finite-M stationarity (2D/3D hard-core bosons + bosonic exchange)" begin
    # 2D hard-core bosons with strong bosonic permutation cycles (superfluid phase)
    U_hc2 = PIMC.prepare_interaction(
        PairPotentialInteraction(HardCorePotential(0.3); rmax = 1.8, ngrid = 35, nangle = 12, nsquare = 8),
        2, 0.25, 0.5,
    )
    make_sf(seed) = System(NoPotential(), U_hc2; dim = 2, N = 4, M = 8, β = 2.0, L = 4.5, seed)
    s_ref = make_sf(11)
    m_ref = (Displace(0.8; weight = 6), Reshape(4; weight = 1), Permute(4; weight = 3))
    thermalise!(s_ref, m_ref; steps = 8_000)
    o_ref = (E = ThermodynamicEnergy(s_ref), R = PairDistance(s_ref), C = PermutationCycles(s_ref), W = WindingSuperfluidFraction(s_ref))
    measure!(s_ref, m_ref, o_ref; steps = 50_000, every = 10)

    s_ec = make_sf(22)
    m_ec = (EventChainDisplace(2.25; weight = 6), Reshape(4; weight = 1), Permute(4; weight = 3))
    thermalise!(s_ec, m_ec; steps = 8_000)
    o_ec = (E = ThermodynamicEnergy(s_ec), R = PairDistance(s_ec), C = PermutationCycles(s_ec), W = WindingSuperfluidFraction(s_ec))
    measure!(s_ec, m_ec, o_ec; steps = 50_000, every = 10)

    @test PIMC.check_invariants(s_ec)
    @test acceptance_rate(m_ec[1]) == 1.0
    for k in (:E, :R, :W)
        er = estimate(o_ref[k])
        ee = estimate(o_ec[k])
        @test abs(er.mean - ee.mean) / hypot(er.error, ee.error) < 3.5
    end
    dr = distribution(o_ref.C)
    de = distribution(o_ec.C)
    for l in 1:4
        @test abs(dr.mean[l] - de.mean[l]) / hypot(dr.error[l], de.error[l]) < 3.5
    end

    # 3D hard-core bosons with CellList active (cache_pairs = false)
    U_hc3 = PIMC.prepare_interaction(
        PairPotentialInteraction(HardCorePotential(0.5); rmax = 1.5, ngrid = 30, nangle = 10, nsquare = 8),
        3, 0.125, 0.5,
    )
    verify_stationarity(
        seed -> System(NoPotential(), U_hc3; dim = 3, N = 8, M = 4, β = 0.5, L = 7.0, seed, cache_pairs = false),
        3.0; steps = 30_000, therm = 4_000,
    )
end

@testset "EventChainDisplace: exact finite-M stationarity (Contact2D, AzizSF He-4, Harmonic, HardRod)" begin
    U_c2 = PIMC.prepare_interaction(ContactInteraction(2.0; rmax = 2.0, ngrid = 50), 2, 0.125, 0.5)
    verify_stationarity(
        seed -> System(NoPotential(), U_c2; dim = 2, N = 4, M = 4, β = 0.5, L = 6.0, seed),
        2.5; steps = 40_000, therm = 5_000,
    )

    U_he = PrimitivePairInteraction(AzizPotential(); rmax = 5.0, cutoff = CutoffMode.ShiftedForce)
    verify_stationarity(
        seed -> System(NoPotential(), U_he; dim = 3, N = 4, M = 4, β = 0.25, L = 10.5, λ = 6.0596, seed),
        4.0; steps = 40_000, therm = 5_000, check_virial = true,
    )

    verify_stationarity(
        seed -> System(NoPotential(), HarmonicInteraction(1.0); dim = 2, N = 3, M = 4, β = 1.0, L = 6.0, seed),
        2.5; steps = 40_000, therm = 5_000,
    )

    verify_stationarity(
        seed -> System(NoPotential(), HardRodInteraction(0.4); dim = 1, N = 3, M = 4, β = 1.0, L = 8.0, seed),
        3.0; steps = 40_000, therm = 5_000,
    )
end

@testset "EventChainDisplace: GrandCanonical worm + EventChainDisplace exact stationarity" begin
    # 2D hard-core bosons in GrandCanonical ensemble: hybrid worm + EventChainDisplace
    # leaves Sector.G untouched and preserves π(R, P) in Sector.Z.
    U_hc2 = PIMC.prepare_interaction(
        PairPotentialInteraction(HardCorePotential(0.3); rmax = 1.5, ngrid = 30, nangle = 10, nsquare = 8),
        2, 0.25, 0.5,
    )
    ens = GrandCanonical(0.8; capacity = 12)
    make_gc(seed) = System(NoPotential(), U_hc2; dim = 2, N = 3, M = 4, β = 1.0, L = 4.5, ensemble = ens, seed, cache_pairs = false)

    s_ref = make_gc(301)
    m_ref = (Displace(0.8; weight = 4), Reshape(2; weight = 2), OpenClose(2; weight = 2), AdvanceRecede(2; weight = 2), Swap(2; weight = 2))
    thermalise!(s_ref, m_ref; steps = 12_000)
    o_ref = (
        E = ThermodynamicEnergy(s_ref),
        N = ParticleNumber(s_ref),
        CF = CondensateFraction(s_ref, m_ref),
        W = WindingSuperfluidFraction(s_ref),
    )
    measure!(s_ref, m_ref, o_ref; steps = 80_000, every = 10)

    s_ec = make_gc(402)
    m_ec = (EventChainDisplace(2.25; weight = 4), Reshape(2; weight = 2), OpenClose(2; weight = 2), AdvanceRecede(2; weight = 2), Swap(2; weight = 2))
    thermalise!(s_ec, m_ec; steps = 12_000)
    o_ec = (
        E = ThermodynamicEnergy(s_ec),
        N = ParticleNumber(s_ec),
        CF = CondensateFraction(s_ec, m_ec),
        W = WindingSuperfluidFraction(s_ec),
    )
    measure!(s_ec, m_ec, o_ec; steps = 80_000, every = 10)

    @test PIMC.check_invariants(s_ec)
    @test attempts(m_ec[1]) > 0
    # Rejection-free whenever N >= 1; only vacuum N == 0 attempts return false.
    @test acceptance_rate(m_ec[1]) > 0.9
    for k in keys(o_ref)
        er = estimate(o_ref[k])
        ee = estimate(o_ec[k])
        @test abs(er.mean - ee.mean) / hypot(er.error, ee.error) < 3.5
    end
end

@testset "EventChainDisplace: ScaledInteraction with scale = 0.0" begin
    for (U, dim, L) in (
            (ScaledInteraction(HarmonicInteraction(1.0), 0.0), 2, 6.0),
            (ScaledInteraction(PrimitivePairInteraction(AzizPotential(); rmax = 3.0), 0.0), 3, 9.0),
        )
        s = System(NoPotential(), U; dim, N = 3, M = 4, β = 1.0, L, seed = 77)
        m = EventChainDisplace(2.0)
        thermalise!(s, (m,); steps = 50)
        @test PIMC.check_invariants(s)
        @test attempts(m) == 50
        @test acceptance_rate(m) == 1.0
    end
end
