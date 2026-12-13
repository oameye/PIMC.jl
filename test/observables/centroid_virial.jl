# CentroidVirialEnergy: compatibility, exact finite-M agreement in periodic boxes
# (with permutations and winding), optical lattices, traps with pair interactions,
# Takahashi-Imada fourth-order action, grand-canonical ensemble, variance reduction
# at large M, and replica pooling.
using PIMC, Test
using PIMC: observe!
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))
include(joinpath(@__DIR__, "..", "helpers", "replicas.jl"))

@testset "CentroidVirialEnergy compatibility and boundary checks" begin
    # Periodic box without confinement works (unlike VirialEnergy).
    free = System(NoPotential(); N = 2, M = 16, β = 1.0, L = 4.0, seed = 1)
    @test CentroidVirialEnergy(free) isa CentroidVirialEnergy

    # Periodic optical lattice works (unlike VirialEnergy).
    V = OpticalLattice(4.0, lattice_angles(1); scale = 0.5)
    lat = System(V; N = 2, M = 16, β = 1.0, L = 4.0, seed = 1)
    @test CentroidVirialEnergy(lat) isa CentroidVirialEnergy

    # Too-small box where single-link periodic images carry weight throws.
    coarse = System(NoPotential(); N = 2, M = 4, β = 0.5, L = 2.0, dim = 2, seed = 1)
    @test_throws ArgumentError CentroidVirialEnergy(coarse)

    # Interactions without pair_gradient throw.
    contact = System(HarmonicTrap(1.0), ContactInteraction(1.0; rmax = 1.0, ngrid = 16); N = 2, M = 8, β = 1.0, L = 12.0, seed = 1, initial_extent = 2.0)
    @test_throws ArgumentError CentroidVirialEnergy(contact)
    aziz = System(NoPotential(), PrimitivePairInteraction(AzizPotential(); rmax = 3.5); N = 2, M = 20, β = 0.5, L = 8.0, dim = 3, λ = 6.0596, seed = 1)
    @test_throws ArgumentError CentroidVirialEnergy(aziz)

    # Mismatched system passed to measure! or observe! is rejected safely.
    ec = CentroidVirialEnergy(free)
    other_M = System(NoPotential(); N = 2, M = 20, β = 1.0, L = 4.0, seed = 1)
    @test_throws ArgumentError measure!(other_M, (Displace(0.5),), (ec,); steps = 10)
    other_N = System(NoPotential(); N = 4, M = 16, β = 1.0, L = 4.0, seed = 1)
    @test_throws BoundsError observe!(ec, other_N)
    @test_throws ArgumentError estimate(CentroidVirialEnergy(free))
end

@testset "CentroidVirialEnergy: free bosons in a periodic box with winding and permutations" begin
    N, M, β, L, λ = 4, 16, 1.0, 4.0, 0.5
    exact, _ = free_bosons(β, L, λ, 2, N)
    for (name, build, seed) in (("canonical", canonical_moves, 41), ("worm", worm_moves, 42))
        s = System(NoPotential(); N, M, β, L, λ, seed)
        Et, Ec = sample!(
            s, build(s), (ThermodynamicEnergy(s), CentroidVirialEnergy(s));
            thermalisation = 30_000, steps = 400_000,
        )
        et, ec = estimate(Et), estimate(Ec)
        @test agrees(et, exact)
        @test agrees(ec, exact)
        # Centroid virial eliminates the O(M) kinetic variance.
        @test ec.error < et.error / 2
    end
end

@testset "CentroidVirialEnergy: single free particle on a winding ring" begin
    M, β, L, λ = 16, 1.0, 2.0, 0.5
    s = System(NoPotential(); N = 1, M, β, L, λ, dim = 1, seed = 43)
    Et, Ec = sample!(
        s, (Displace(0.5), Reshape(12)), (ThermodynamicEnergy(s), CentroidVirialEnergy(s));
        thermalisation = 20_000, steps = 400_000,
    )
    exact, _ = free_bosons(β, L, λ, 1, 1)
    @test agrees(estimate(Et), exact)
    @test agrees(estimate(Ec), exact)
    @test estimate(Ec).error < estimate(Et).error / 2
end

@testset "CentroidVirialEnergy: trapped interacting bosons (Primitive and TakahashiImada)" begin
    # Primitive action with HarmonicTrap + HarmonicInteraction against exact finite-M energy.
    N, M, β, κ = 2, 10, 1.0, 2.0
    exact_prim = exact_energy_2(β, M, 2; κ, bosons = true)
    s = System(HarmonicTrap(1.0), HarmonicInteraction(κ); N, M, β, L = 16.0, seed = 44, initial_extent = 2.0)
    Et, Ev, Ec = sample!(
        s, canonical_moves(s), (ThermodynamicEnergy(s), VirialEnergy(s), CentroidVirialEnergy(s));
        thermalisation = 20_000, steps = 400_000,
    )
    @test agrees(estimate(Et), exact_prim)
    @test agrees(estimate(Ev), exact_prim)
    @test agrees(estimate(Ec), exact_prim)

    # TakahashiImada with coupled pair forces (HarmonicTrap + HarmonicInteraction).
    s_ti = System(HarmonicTrap(1.0), HarmonicInteraction(1.0); N = 3, M = 8, β = 2.0, L = 16.0, action = TakahashiImada(), seed = 45, initial_extent = 2.0)
    Et_ti, Ev_ti, Ec_ti = sample!(
        s_ti, (Displace(1.0), Reshape(4), Permute(4)), (ThermodynamicEnergy(s_ti), VirialEnergy(s_ti), CentroidVirialEnergy(s_ti));
        thermalisation = 30_000, steps = 400_000,
    )
    et_ti, ev_ti, ec_ti = estimate(Et_ti), estimate(Ev_ti), estimate(Ec_ti)
    @test abs(ec_ti.mean - ev_ti.mean) < 4 * hypot(ec_ti.error, ev_ti.error)
    @test abs(ec_ti.mean - et_ti.mean) < 4 * hypot(ec_ti.error, et_ti.error)
end

@testset "CentroidVirialEnergy: periodic optical lattice (Primitive and TakahashiImada) and variance reduction" begin
    V = OpticalLattice(4.0, lattice_angles(1); scale = 0.5)
    # Primitive at M = 64: VirialEnergy is unavailable, CentroidVirialEnergy cuts error dramatically.
    s = System(V; N = 4, M = 64, β = 2.0, L = 4.0, seed = 46)
    @test_throws ArgumentError VirialEnergy(s)
    Et, Ec = sample!(
        s, canonical_moves(s), (ThermodynamicEnergy(s), CentroidVirialEnergy(s));
        thermalisation = 20_000, steps = 200_000,
    )
    et, ec = estimate(Et), estimate(Ec)
    @test abs(ec.mean - et.mean) < 4 * hypot(ec.error, et.error)
    @test ec.error < et.error / 3

    # TakahashiImada in a periodic optical lattice.
    s_ti = System(V; N = 4, M = 16, β = 2.0, L = 4.0, action = TakahashiImada(), seed = 47)
    Et_ti, Ec_ti = sample!(
        s_ti, canonical_moves(s_ti), (ThermodynamicEnergy(s_ti), CentroidVirialEnergy(s_ti));
        thermalisation = 20_000, steps = 200_000,
    )
    et_ti, ec_ti = estimate(Et_ti), estimate(Ec_ti)
    @test abs(ec_ti.mean - et_ti.mean) < 4 * hypot(ec_ti.error, et_ti.error)
    @test ec_ti.error < et_ti.error
end

@testset "CentroidVirialEnergy: grand-canonical ensemble including N = 0" begin
    V = OpticalLattice(4.0, lattice_angles(1); scale = 0.5)
    s = System(V; N = 2, M = 16, β = 2.0, L = 4.0, seed = 48, ensemble = GrandCanonical(0.75; capacity = 8))
    Et, Ec = sample!(
        s, worm_moves(s), (ThermodynamicEnergy(s), CentroidVirialEnergy(s));
        thermalisation = 30_000, steps = 300_000,
    )
    et_gc, ec_gc = estimate(Et), estimate(Ec)
    @test abs(ec_gc.mean - et_gc.mean) < 4 * hypot(ec_gc.error, et_gc.error)
end

@testset "CentroidVirialEnergy: replicas pooling (SerialEx vs ThreadedEx)" begin
    V = OpticalLattice(4.0, lattice_angles(1); scale = 0.5)
    s = System(V; N = 4, M = 16, β = 1.0, L = 4.0, seed = 49)
    moves = canonical_moves(s)
    thermalise!(s, moves; steps = 5_000)
    r_serial = Replicas(s, moves; count = 4, executor = SerialEx())
    r_threaded = Replicas(s, moves; count = 4, executor = ThreadedEx())
    o_serial = (CentroidVirialEnergy(s),)
    o_threaded = (CentroidVirialEnergy(s),)
    measure!(r_serial, o_serial; steps = 5_000)
    measure!(r_threaded, o_threaded; steps = 5_000)
    @test estimate(o_serial[1]) == estimate(o_threaded[1])
    @test sample_count(o_serial[1]) == sample_count(o_threaded[1])
    @test replica_error(o_serial[1]) == replica_error(o_threaded[1])
    @test replica_error(o_serial[1]) > 0
end
