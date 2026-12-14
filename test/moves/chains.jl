# Chains side by side (docs/derivations.md §24, ADR 0087): the counter-based streams, the executor
# KernelEx on the host loop, independence of the storage layout, resumption, and the energy of a
# batch against the exact finite-M value with shared and with own choices.
using PIMC, Test, Random, Adapt, KernelAbstractions
using PIMC: ChainFirst, ChainLast, HostLoop, PhiloxStream, philox4x32, uniform, normal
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
    # Tail beyond the ziggurat cutoff (ZIG_R ≈ 3.654): expected prob ≈ 2.58e-4 (~52 in 200k)
    ntail = count(y -> abs(y) > 3.6541528853610092, x)
    @test 20 <= ntail <= 100
    @test all(i -> 1 <= rand(r, 1:3) <= 3, 1:100)
end

@testset "uniform and normal are rand and randn of a standard-library generator" begin
    a, b = Xoshiro(3), Xoshiro(3)
    @test [uniform(a) for _ in 1:10] == [rand(b) for _ in 1:10]
    @test [normal(a) for _ in 1:10] == [randn(b) for _ in 1:10]
end

pair_system(seed) = System(HarmonicTrap(1.0), HarmonicInteraction(2.0); N = 2, M = 10, β = 1.0, L = 16.0, seed, initial_extent = 2.0)

moves_of_pair() = (Displace(1.0), Reshape(5), Permute(5))
function run(s, moves, thermalise, measure; count, layout = ChainLast(), shared_choices = true)
    ex = KernelEx(HostLoop(); layout, shared_choices)
    r = Replicas(s, moves; count, executor = ex)
    thermalise!(r; steps = thermalise, executor = ex)
    o = (ThermodynamicEnergy(s),)
    foreach(n -> measure!(r, o; steps = n, executor = ex), measure)
    return o[1]
end

@testset "the replicas of a batch are different chains" begin
    s = pair_system(5)
    o = run(s, moves_of_pair(), 3_000, (3_000,); count = 6)
    @test sample_count(o) == 6 * 300
    @test replica_error(o) > 0
end

@testset "the storage layout does not change the chains" begin
    s = pair_system(6)
    a = run(s, moves_of_pair(), 2_000, (2_000,); count = 5, layout = ChainLast())
    b = run(s, moves_of_pair(), 2_000, (2_000,); count = 5, layout = ChainFirst())
    @test estimate(a) == estimate(b)
    @test replica_error(a) == replica_error(b)
end

@testset "measuring in two calls is one call" begin
    s = pair_system(8)
    moves = (Displace(1.0), Reshape(5))
    ex = KernelEx(HostLoop())
    one, two = Replicas(s, moves; count = 3, executor = ex), Replicas(s, moves; count = 3, executor = ex)
    thermalise!(one; steps = 1_000, executor = ex)
    thermalise!(two; steps = 400, executor = ex)
    thermalise!(two; steps = 600, executor = ex)
    # a call starts new streams, so two calls are a different chain; the samples of both are
    # of the same distribution
    o1, o2 = (ThermodynamicEnergy(s),), (ThermodynamicEnergy(s),)
    measure!(one, o1; steps = 2_000, executor = ex)
    measure!(two, o2; steps = 1_200, executor = ex)
    measure!(two, o2; steps = 800, executor = ex)
    @test sample_count(o1[1]) == sample_count(o2[1])
    e1, e2 = estimate(o1[1]), estimate(o2[1])
    @test abs(e1.mean - e2.mean) < 5 * hypot(e1.error, e2.error)
end

@testset "energy of a batch, $(shared ? "shared" : "own") choices" for (shared, seed) in ((true, 21), (false, 22))
    s = pair_system(seed)
    o = run(s, (Displace(1.0), Reshape(5)), 10_000, (40_000,); count = 32, shared_choices = shared)
    exact = exact_energy_2(1.0, 10, 2; κ = 2.0, bosons = false)
    e = estimate(o)
    @info "KernelEx, shared choices = $shared" exact e replica_error(o)
    @test agrees(e, exact)
    @test abs(e.mean - exact) < 4 * replica_error(o)
end

# Permute dominates: its shared start (n₁, j₀) with the partner drawn by each chain
@testset "energy of three bosons, Permute with shared choices" begin
    s = System(HarmonicTrap(1.0), HarmonicInteraction(1.0); N = 3, M = 12, β = 1.0, L = 16.0, seed = 23, initial_extent = 2.0)
    o = run(s, (Displace(1.0), Reshape(4), Permute(4; weight = 10)), 10_000, (40_000,); count = 32)
    exact = pair_bosons(1.0, 12, 2, 3; κ = 1.0)[1]
    e = estimate(o)
    @info "KernelEx, three bosons" exact e replica_error(o)
    @test agrees(e, exact)
    @test abs(e.mean - exact) < 4 * replica_error(o)
end

@testset "KernelAbstractions extension matches HostLoop across observables and models" begin
    s = pair_system(11)
    moves = moves_of_pair()
    host_ex = KernelEx(HostLoop(); layout = ChainFirst())
    ka_ex = KernelEx(KernelAbstractions.CPU(); layout = ChainFirst())
    r_host = Replicas(s, moves; count = 4, executor = host_ex)
    r_ka = Replicas(s, moves; count = 4, executor = ka_ex)
    thermalise!(r_host; steps = 200, executor = host_ex)
    thermalise!(r_ka; steps = 200, executor = ka_ex)
    obs_host = (
        energy = ThermodynamicEnergy(s),
        virial = VirialEnergy(s),
        density = Density(s; nbins = 4),
        pair = PairDistance(s; nbins = 8),
        cycles = PermutationCycles(s),
        rot = RotationalSuperfluidFraction(s; nbins = 4),
        n = ParticleNumber(s),
    )
    obs_ka = (
        energy = ThermodynamicEnergy(s),
        virial = VirialEnergy(s),
        density = Density(s; nbins = 4),
        pair = PairDistance(s; nbins = 8),
        cycles = PermutationCycles(s),
        rot = RotationalSuperfluidFraction(s; nbins = 4),
        n = ParticleNumber(s),
    )
    measure!(r_host, obs_host; steps = 400, every = 10, executor = host_ex)
    measure!(r_ka, obs_ka; steps = 400, every = 10, executor = ka_ex)
    @test isapprox(estimate(obs_host.energy).mean, estimate(obs_ka.energy).mean; rtol = 1.0e-10)
    @test isapprox(estimate(obs_host.virial).mean, estimate(obs_ka.virial).mean; rtol = 1.0e-10)
    @test isapprox(distribution(obs_host.density).mean, distribution(obs_ka.density).mean; rtol = 1.0e-10, atol = 1.0e-12)
    @test isapprox(estimate(obs_host.pair).mean, estimate(obs_ka.pair).mean; rtol = 1.0e-10)
    @test isapprox(estimate(obs_host.cycles).mean, estimate(obs_ka.cycles).mean; rtol = 1.0e-10)
    @test isapprox(estimate(obs_host.rot).mean, estimate(obs_ka.rot).mean; rtol = 1.0e-10, atol = 1.0e-12)
    @test isapprox(estimate(obs_host.n).mean, estimate(obs_ka.n).mean; rtol = 1.0e-10)

    # Periodic lattice + ContactPropagator + winding observables on KA backend
    sl = System(OpticalLattice(2.0, lattice_angles(1)), ContactInteraction(0.5; rmax = 1.0, ngrid = 16); N = 2, M = 6, β = 1.0, L = 4.0, seed = 12)
    ml = canonical_moves(sl)
    rl_host = Replicas(sl, ml; count = 4, executor = host_ex)
    rl_ka = Replicas(sl, ml; count = 4, executor = ka_ex)
    ol_host = (
        ThermodynamicEnergy(sl),
        WindingNumber(sl; wmax = 2),
        WindingSuperfluidFraction(sl),
        WindingSuperfluidFraction(sl, Cells(2)),
    )
    ol_ka = (
        ThermodynamicEnergy(sl),
        WindingNumber(sl; wmax = 2),
        WindingSuperfluidFraction(sl),
        WindingSuperfluidFraction(sl, Cells(2)),
    )
    measure!(rl_host, ol_host; steps = 200, every = 10, executor = host_ex)
    measure!(rl_ka, ol_ka; steps = 200, every = 10, executor = ka_ex)
    @test all(o -> sample_count(o) == 4 * 20, ol_ka)
    @test isapprox(estimate(ol_host[1]).mean, estimate(ol_ka[1]).mean; rtol = 1.0e-10)
    @test isapprox(estimate(ol_host[3]).mean, estimate(ol_ka[3]).mean; rtol = 1.0e-10, atol = 1.0e-12)

    # PairPotentialPropagator (HardCorePotential) on KA backend
    sp = System(NoPotential(), PairPotentialInteraction(HardCorePotential(0.2); rmax = 0.8, ngrid = 12); N = 2, M = 6, β = 1.0, L = 4.0, dim = 2, seed = 13)
    mp = canonical_moves(sp)
    rp_host = Replicas(sp, mp; count = 4, executor = host_ex)
    rp_ka = Replicas(sp, mp; count = 4, executor = ka_ex)
    op_host = (ThermodynamicEnergy(sp),)
    op_ka = (ThermodynamicEnergy(sp),)
    measure!(rp_host, op_host; steps = 200, every = 10, executor = host_ex)
    measure!(rp_ka, op_ka; steps = 200, every = 10, executor = ka_ex)
    @test isapprox(estimate(op_host[1]).mean, estimate(op_ka[1]).mean; rtol = 1.0e-10)

    # TakahashiImada on KernelEx (HostLoop; tested on GPU backend separately)
    st = System(HarmonicTrap(1.0), HarmonicInteraction(0.5); N = 2, M = 6, β = 1.0, L = 16.0, action = TakahashiImada(), seed = 14, initial_extent = 2.0)
    mt = canonical_moves(st)
    rt = Replicas(st, mt; count = 4, executor = host_ex)
    obs_ti = (ThermodynamicEnergy(st), VirialEnergy(st))
    measure!(rt, obs_ti; steps = 200, every = 10, executor = host_ex)
    @test all(o -> sample_count(o) == 4 * 20, obs_ti)
end

struct UnknownMove <: PIMC.AbstractMove
    weight::Float64
end
struct UnknownObservable end

@testset "multi-device KernelEx shards replicas and pools in order" begin
    @test_throws ArgumentError KernelEx(HostLoop(), identity, Int[])
    seen = Threads.Atomic{Int}(0)
    ex = KernelEx(HostLoop(), d -> Threads.atomic_add!(seen, d), 1:3; layout = ChainLast())
    s = pair_system(21)
    r = Replicas(s, moves_of_pair(); count = 10, executor = ex)
    thermalise!(r; steps = 200, executor = ex)
    @test seen[] == 1 + 2 + 3
    obs = (energy = ThermodynamicEnergy(s), virial = VirialEnergy(s))
    measure!(r, obs; steps = 200, every = 10, executor = ex)
    @test sample_count(obs.energy) == 10 * 20
    @test sample_count(obs.virial) == 10 * 20
    @test replica_error(obs.energy) > 0
    @test seen[] == 2 * (1 + 2 + 3)
end

@testset "what a batch holds" begin
    s = pair_system(9)
    ex = KernelEx(HostLoop())
    r = Replicas(s, (Displace(1.0), UnknownMove(1.0)); count = 2, executor = ex)
    @test_throws ArgumentError thermalise!(r; steps = 10, executor = ex)
    r = Replicas(s, (Displace(1.0),); count = 2, executor = ex)
    @test_throws ArgumentError measure!(r, (UnknownObservable(),); steps = 10, executor = ex)
    g = System(HarmonicTrap(1.0); N = 1, M = 8, β = 1.0, L = 16.0, ensemble = GrandCanonical(0.0; capacity = 3), seed = 1)
    @test_throws ArgumentError thermalise!(Replicas(g, (Displace(1.0),); count = 2, executor = ex); steps = 10, executor = ex)
    gw = System(HarmonicTrap(1.0); N = 1, M = 6, β = 1.0, L = 16.0, dim = 2, ensemble = GrandCanonical(0.0; capacity = 4), seed = 15)
    wm = worm_moves(gw)
    ka_ex = KernelEx(KernelAbstractions.CPU())
    rg = Replicas(gw, wm; count = 2, executor = ka_ex)
    thermalise!(rg; steps = 200, executor = ka_ex)
    @test_throws ArgumentError measure!(rg, (RegionDensityMatrix(gw, wm, OscillatorBasis(; length = 1.0, nmax = 2)),); steps = 10, every = 5, executor = ka_ex)
    @test_throws ArgumentError measure!(rg, (RegionDensityMatrix(gw, wm, [Shell([0.0, 0.0]; rmax = 1.0)]),); steps = 10, every = 5, executor = ka_ex)
    rdm_cells = RegionDensityMatrix(gw, wm, Cells(2))
    measure!(rg, (rdm_cells,); steps = 20, every = 5, executor = ka_ex)
    @test sample_count(rdm_cells) >= 0
end
