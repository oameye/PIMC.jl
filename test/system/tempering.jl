# Non-reversible parallel tempering (DEO schedule): boundary checks, bit-identity of
# SerialEx and ThreadedEx, invariants across actions and ensembles, swap rates, round trips,
# and exact finite-M stationarity on grand-canonical μ, canonical β, and coupling κ ladders.
using PIMC, Test
using PIMC: check_invariants, pair_action, prepare_interaction
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))

@testset "Boundary checks" begin
    s1 = System(HarmonicTrap(1.0); N = 2, M = 8, β = 1.0, L = 16.0, seed = 1)
    s2 = System(HarmonicTrap(1.0); N = 2, M = 8, β = 1.5, L = 16.0, seed = 2)
    m = canonical_moves(s1)

    @test_throws ArgumentError Tempering([s1], m)
    @test_throws ArgumentError Tempering([s1, s2], [m])
    @test_throws ArgumentError Tempering([s1, s1], m)
    @test_throws ArgumentError Tempering([s1, s2], ())

    s_dim = System(HarmonicTrap(1.0); N = 2, M = 8, β = 1.0, L = 16.0, dim = 1, seed = 3)
    s_M = System(HarmonicTrap(1.0); N = 2, M = 10, β = 1.0, L = 16.0, seed = 4)
    s_L = System(HarmonicTrap(1.0); N = 2, M = 8, β = 1.0, L = 12.0, seed = 5)
    s_λ = System(HarmonicTrap(1.0); N = 2, M = 8, β = 1.0, L = 16.0, λ = 1.0, seed = 6)
    s_N = System(HarmonicTrap(1.0); N = 3, M = 8, β = 1.0, L = 16.0, seed = 7)
    @test_throws ArgumentError Tempering([s1, s_dim], m)
    @test_throws ArgumentError Tempering([s1, s_M], m)
    @test_throws ArgumentError Tempering([s1, s_L], m)
    @test_throws ArgumentError Tempering([s1, s_λ], m)
    @test_throws ArgumentError Tempering([s1, s_N], m)

    g1 = System(HarmonicTrap(1.0); N = 1, M = 8, β = 1.0, L = 16.0, ensemble = GrandCanonical(0.5; capacity = 8), seed = 8)
    g2 = System(HarmonicTrap(1.0); N = 1, M = 8, β = 1.0, L = 16.0, ensemble = GrandCanonical(1.0; capacity = 10), seed = 9)
    @test_throws ArgumentError Tempering([g1, g2], worm_moves(g1))

    t = Tempering([s1, s2], m)
    @test length(t) == 2
    @test t[1] === s1
    @test t[2] === s2
    @test swap_rates(t) == [0.0]
    @test round_trips(t) == 0

    @test_throws ArgumentError thermalise!(t; steps = -1)
    @test_throws ArgumentError thermalise!(t; steps = 10, swap_every = 0)
    obs = [(ThermodynamicEnergy(t[i]),) for i in eachindex(t)]
    @test_throws ArgumentError measure!(t, obs; steps = -1)
    @test_throws ArgumentError measure!(t, obs; steps = 10, swap_every = 0)
    @test_throws ArgumentError measure!(t, obs; steps = 10, every = 0)
    @test_throws ArgumentError measure!(t, [obs[1]]; steps = 10)
end

@testset "SerialEx and ThreadedEx agree to the bit" begin
    function run_beta_ladder(executor)
        βs = [0.6, 0.9, 1.3, 1.8]
        systems = [
            System(HarmonicTrap(1.0), HarmonicInteraction(1.0); N = 2, M = 8, β, L = 16.0, seed = 10 + i, initial_extent = 2.0)
                for (i, β) in enumerate(βs)
        ]
        moves = [canonical_moves(s) for s in systems]
        t = Tempering(systems, moves)
        thermalise!(t; steps = 2_000, swap_every = 50, executor)
        obs = [(; E = ThermodynamicEnergy(s)) for s in systems]
        measure!(t, obs; steps = 4_000, swap_every = 50, every = 10, executor)
        return (
            means = [estimate(o.E) for o in obs],
            rates = swap_rates(t),
            trips = round_trips(t),
            pos = [copy(positions(t[i])) for i in eachindex(t)],
        )
    end

    a = run_beta_ladder(SerialEx())
    b = run_beta_ladder(ThreadedEx())
    @test isequal(a.means, b.means)
    @test isequal(a.rates, b.rates)
    @test a.trips == b.trips
    @test isequal(a.pos, b.pos)

    function run_mu_ladder(executor)
        μs = [0.2, 0.8, 1.4, 2.0]
        systems = [
            System(HarmonicTrap(1.0); N = 2, M = 8, β = 1.0, L = 16.0, ensemble = GrandCanonical(μ; capacity = 12), seed = 20 + i)
                for (i, μ) in enumerate(μs)
        ]
        moves = [worm_moves(s) for s in systems]
        t = Tempering(systems, moves)
        thermalise!(t; steps = 3_000, swap_every = 50, executor)
        obs = [(ThermodynamicEnergy(s), ParticleNumber(s)) for s in systems]
        measure!(t, obs; steps = 4_000, swap_every = 50, every = 10, executor)
        return (
            E = [estimate(o[1]) for o in obs],
            N = [estimate(o[2]) for o in obs],
            rates = swap_rates(t),
            trips = round_trips(t),
        )
    end

    ga = run_mu_ladder(SerialEx())
    gb = run_mu_ladder(ThreadedEx())
    @test isequal(ga.E, gb.E)
    @test isequal(ga.N, gb.N)
    @test isequal(ga.rates, gb.rates)
    @test ga.trips == gb.trips
end

@testset "Invariants hold after tempering across actions and ensembles" begin
    # Takahashi-Imada with coupled forces (pair potential) across β ladder.
    systems_ti = [
        System(
            HarmonicTrap(1.0), HarmonicInteraction(1.0);
            N = 2, M = 6, β, L = 16.0, action = TakahashiImada(), seed = 30 + i, initial_extent = 2.0,
        )
            for (i, β) in enumerate([0.6, 1.0, 1.5])
    ]
    t_ti = Tempering(systems_ti, [canonical_moves(s) for s in systems_ti])
    thermalise!(t_ti; steps = 1_000, swap_every = 25, executor = ThreadedEx())
    obs_ti = [(ThermodynamicEnergy(s),) for s in systems_ti]
    measure!(t_ti, obs_ti; steps = 2_000, swap_every = 25, every = 10, executor = ThreadedEx())
    for i in eachindex(t_ti)
        @test check_invariants(t_ti[i])
    end
    @test all(>(0.0), swap_rates(t_ti))

    # Grand-canonical Takahashi-Imada (uncoupled forces) across μ ladder with worm moves.
    systems_gc = [
        System(
            HarmonicTrap(1.0);
            N = 2, M = 6, β = 1.0, L = 16.0, action = TakahashiImada(),
            ensemble = GrandCanonical(μ; capacity = 10), seed = 40 + i,
        )
            for (i, μ) in enumerate([0.3, 0.9, 1.5])
    ]
    t_gc = Tempering(systems_gc, [worm_moves(s) for s in systems_gc])
    thermalise!(t_gc; steps = 2_000, swap_every = 25, executor = ThreadedEx())
    obs_gc = [(ThermodynamicEnergy(s), ParticleNumber(s)) for s in systems_gc]
    measure!(t_gc, obs_gc; steps = 2_000, swap_every = 25, every = 10, executor = ThreadedEx())
    for i in eachindex(t_gc)
        @test check_invariants(t_gc[i])
    end
    @test all(>(0.0), swap_rates(t_gc))

    # Varying trap stiffness k with Takahashi-Imada.
    systems_k = [
        System(HarmonicTrap(k); N = 2, M = 6, β = 1.0, L = 16.0, action = TakahashiImada(), seed = 50 + i)
            for (i, k) in enumerate([0.5, 1.0, 2.0])
    ]
    t_k = Tempering(systems_k, [canonical_moves(s) for s in systems_k])
    thermalise!(t_k; steps = 1_000, swap_every = 25, executor = SerialEx())
    for i in eachindex(t_k)
        @test check_invariants(t_k[i])
    end
    @test all(>(0.0), swap_rates(t_k))
end

@testset "Grand-canonical μ ladder stationarity against exact finite-M" begin
    β, M, dim, cap = 1.0, 8, 2, 14
    μs = [0.2, 0.8, 1.4, 2.0]
    systems = [
        System(HarmonicTrap(1.0); N = 2, M, β, L = 16.0, dim, ensemble = GrandCanonical(μ; capacity = cap), seed = 100 + i)
            for (i, μ) in enumerate(μs)
    ]
    moves = [worm_moves(s) for s in systems]
    t = Tempering(systems, moves)
    thermalise!(t; steps = 20_000, swap_every = 50, executor = ThreadedEx())
    obs = [(; E = ThermodynamicEnergy(s), N = ParticleNumber(s)) for s in systems]
    measure!(t, obs; steps = 120_000, swap_every = 50, every = 10, executor = ThreadedEx())

    τ = β / M
    z(k) = exp(dim * mode_lnz(periodic(k * M), τ, 1.0))
    ε(k) = dim * k * mode_energy(periodic(k * M), τ, 1.0, k * M)
    Z, E_canon = ideal_boson_ladder(z, ε, cap)

    for (i, μ) in enumerate(μs)
        @test check_invariants(t[i])
        exact = grand_canonical_moments(Z, E_canon, β, μ; V = 16.0^dim)
        @test agrees(estimate(obs[i].E), exact.energy)
        @test agrees(estimate(obs[i].N), exact.N)
    end
    @test all(>(0.1), swap_rates(t))
    @test round_trips(t) > 0
end

@testset "Canonical β ladder stationarity against exact finite-M" begin
    M, dim, κ = 8, 2, 1.0
    βs = [0.5, 0.8, 1.2, 1.8]
    systems = [
        System(HarmonicTrap(1.0), HarmonicInteraction(κ); N = 2, M, β, L = 16.0, dim, seed = 200 + i, initial_extent = 2.0)
            for (i, β) in enumerate(βs)
    ]
    moves = [canonical_moves(s) for s in systems]
    t = Tempering(systems, moves)
    thermalise!(t; steps = 15_000, swap_every = 50, executor = ThreadedEx())
    obs = [(; E = ThermodynamicEnergy(s)) for s in systems]
    measure!(t, obs; steps = 100_000, swap_every = 50, every = 10, executor = ThreadedEx())

    for (i, β) in enumerate(βs)
        @test check_invariants(t[i])
        exact = exact_energy_2(β, M, dim; κ, bosons = true)
        @test agrees(estimate(obs[i].E), exact)
    end
    @test all(>(0.1), swap_rates(t))
    @test round_trips(t) > 0
end

@testset "Canonical interaction coupling κ ladder stationarity against exact finite-M" begin
    β, M, dim = 1.0, 8, 2
    κs = [0.0, 1.0, 2.5]
    systems = [
        System(HarmonicTrap(1.0), HarmonicInteraction(κ); N = 2, M, β, L = 16.0, dim, seed = 300 + i, initial_extent = 2.0)
            for (i, κ) in enumerate(κs)
    ]
    moves = [canonical_moves(s) for s in systems]
    t = Tempering(systems, moves)
    thermalise!(t; steps = 15_000, swap_every = 50, executor = ThreadedEx())
    obs = [(; E = ThermodynamicEnergy(s)) for s in systems]
    measure!(t, obs; steps = 100_000, swap_every = 50, every = 10, executor = ThreadedEx())

    for (i, κ) in enumerate(κs)
        @test check_invariants(t[i])
        exact = exact_energy_2(β, M, dim; κ, bosons = true)
        @test agrees(estimate(obs[i].E), exact)
    end
    @test all(>(0.1), swap_rates(t))
    @test round_trips(t) > 0
end

@testset "ScaledInteraction boundary and zero-scale semantics" begin
    @test_throws ArgumentError ScaledInteraction(HarmonicInteraction(1.0), -0.1)
    @test_throws ArgumentError ScaledInteraction(HarmonicInteraction(1.0), Inf)
    @test_throws ArgumentError ScaledInteraction(HarmonicInteraction(1.0), NaN)

    U0 = ScaledInteraction(HardRodInteraction(0.3), 0.0)
    U1 = ScaledInteraction(HardRodInteraction(0.3), 1.0)
    @test pair_action(U0, 0.01, 0.01, 0.0, 0.1, 0.5) === 0.0
    @test pair_action(U1, 0.01, 0.01, 0.0, 0.1, 0.5) == -Inf
    @test prepare_interaction(U0, 1, 0.1, 0.5) === U0
end

@testset "2D ScaledInteraction ladder stationarity against exact finite-M" begin
    β, M, dim, κ_max = 1.0, 8, 2, 2.0
    scales = [0.0, 0.25, 0.5, 0.75, 1.0]
    base = HarmonicInteraction(κ_max)
    systems = [
        System(HarmonicTrap(1.0), ScaledInteraction(base, α); N = 2, M, β, L = 16.0, dim, seed = 400 + i, initial_extent = 2.0)
            for (i, α) in enumerate(scales)
    ]
    moves = [canonical_moves(s) for s in systems]
    t = Tempering(systems, moves)
    thermalise!(t; steps = 15_000, swap_every = 50, executor = ThreadedEx())
    obs = [(; E = ThermodynamicEnergy(s), r2 = PairDistance(s; rmax = 6.0)) for s in systems]
    measure!(t, obs; steps = 120_000, swap_every = 50, every = 10, executor = ThreadedEx())

    for (i, α) in enumerate(scales)
        @test check_invariants(t[i])
        κ = α * κ_max
        @test agrees(estimate(obs[i].E), exact_energy_2(β, M, dim; κ, bosons = true))
        @test agrees(estimate(obs[i].r2), exact_pair_r2(β, M, dim; κ, bosons = true))
    end
    @test all(>(0.1), swap_rates(t))
    @test round_trips(t) > 0
end

@testset "1D ScaledInteraction ladder stationarity against exact finite-M" begin
    β, M, dim, κ_max = 1.0, 8, 1, 2.0
    scales = [0.0, 0.5, 1.0]
    base = HarmonicInteraction(κ_max)
    systems = [
        System(HarmonicTrap(1.0), ScaledInteraction(base, α); N = 2, M, β, L = 16.0, dim, seed = 450 + i, initial_extent = 2.0)
            for (i, α) in enumerate(scales)
    ]
    moves = [canonical_moves(s) for s in systems]
    t = Tempering(systems, moves)
    thermalise!(t; steps = 15_000, swap_every = 50, executor = ThreadedEx())
    obs = [(; E = ThermodynamicEnergy(s)) for s in systems]
    measure!(t, obs; steps = 100_000, swap_every = 50, every = 10, executor = ThreadedEx())

    for (i, α) in enumerate(scales)
        @test check_invariants(t[i])
        κ = α * κ_max
        @test agrees(estimate(obs[i].E), exact_energy_2(β, M, dim; κ, bosons = true))
    end
    @test all(>(0.1), swap_rates(t))
    @test round_trips(t) > 0
end

@testset "Coupled TakahashiImada ScaledInteraction ladder and SerialEx/ThreadedEx bit-identity" begin
    function run_ti_scaled(executor)
        β, M, dim = 1.0, 6, 2
        scales = [0.0, 0.5, 1.0]
        base = HarmonicInteraction(1.5)
        systems = [
            System(
                HarmonicTrap(1.0), ScaledInteraction(base, α);
                N = 2, M, β, L = 16.0, dim, action = TakahashiImada(), seed = 500 + i, initial_extent = 2.0,
            )
                for (i, α) in enumerate(scales)
        ]
        t = Tempering(systems, [canonical_moves(s) for s in systems])
        thermalise!(t; steps = 2_000, swap_every = 25, executor)
        obs = [(; E = ThermodynamicEnergy(s)) for s in systems]
        measure!(t, obs; steps = 4_000, swap_every = 25, every = 10, executor)
        for i in eachindex(t)
            @test check_invariants(t[i])
        end
        return (means = [estimate(o.E) for o in obs], rates = swap_rates(t), trips = round_trips(t))
    end

    a = run_ti_scaled(SerialEx())
    b = run_ti_scaled(ThreadedEx())
    @test isequal(a.means, b.means)
    @test isequal(a.rates, b.rates)
    @test a.trips == b.trips
    @test all(>(0.1), a.rates)
    @test a.trips > 0
end

@testset "Shared-table ContactPropagator ScaledInteraction ladder from ideal gas" begin
    β, M, dim, λ = 1.0, 8, 2, 0.5
    τ = β / M
    U_prep = prepare_interaction(ContactInteraction(1.0; rmax = 3.0, ngrid = 32), dim, τ, λ)
    scales = [0.0, 0.5, 1.0]
    systems = [
        System(HarmonicTrap(1.0), ScaledInteraction(U_prep, α); N = 2, M, β, L = 16.0, dim, λ, seed = 600 + i, initial_extent = 2.0)
            for (i, α) in enumerate(scales)
    ]
    t = Tempering(systems, [canonical_moves(s) for s in systems])
    thermalise!(t; steps = 10_000, swap_every = 50, executor = ThreadedEx())
    obs = [(; E = ThermodynamicEnergy(s)) for s in systems]
    measure!(t, obs; steps = 80_000, swap_every = 50, every = 10, executor = ThreadedEx())

    for i in eachindex(t)
        @test check_invariants(t[i])
    end
    # Rung 1 (scale = 0.0) samples the exact non-interacting ideal Bose gas.
    @test agrees(estimate(obs[1].E), exact_energy_2bosons(β, M, dim))
    @test all(>(0.1), swap_rates(t))
    @test round_trips(t) > 0
end

@testset "External potential depth ladder preserves pair cache invariants" begin
    β, M, dim = 1.0, 6, 2
    angles = lattice_angles(1)
    depths = [0.0, 2.0, 4.0]
    systems = [
        System(OpticalLattice(depth, angles; scale = 0.5), HarmonicInteraction(0.5); N = 2, M, β, L = 8.0, dim, seed = 700 + i)
            for (i, depth) in enumerate(depths)
    ]
    t = Tempering(systems, [canonical_moves(s) for s in systems])
    thermalise!(t; steps = 1_500, swap_every = 25, executor = ThreadedEx())
    obs = [(; E = ThermodynamicEnergy(s)) for s in systems]
    measure!(t, obs; steps = 3_000, swap_every = 25, every = 10, executor = ThreadedEx())
    for i in eachindex(t)
        @test check_invariants(t[i])
    end
    @test all(>(0.05), swap_rates(t))
    @test round_trips(t) > 0
end

@testset "Chin action β ladder stationarity against exact finite-M" begin
    M, dim, κ, α = 6, 2, 1.0, 0.3
    βs = [0.6, 1.0, 1.5]
    systems = [
        System(
            HarmonicTrap(1.0), HarmonicInteraction(κ);
            N = 2, M, β, L = 16.0, dim, action = Chin(; α), seed = 800 + i, initial_extent = 2.0,
        )
            for (i, β) in enumerate(βs)
    ]
    moves = [canonical_moves(s) for s in systems]
    t = Tempering(systems, moves)
    thermalise!(t; steps = 10_000, swap_every = 50, executor = ThreadedEx())
    obs = [(; E = ThermodynamicEnergy(s)) for s in systems]
    measure!(t, obs; steps = 80_000, swap_every = 50, every = 10, executor = ThreadedEx())

    for (i, β) in enumerate(βs)
        @test check_invariants(t[i])
        exact = chin_energy_2(β, M, dim, α; κ, bosons = true)
        @test agrees(estimate(obs[i].E), exact)
    end
    @test all(>(0.1), swap_rates(t))
    @test round_trips(t) > 0
end

@testset "Grand-canonical ScaledInteraction(EwaldCoulomb) self-energy stationarity" begin
    β, M, dim, L, λ, g, μ = 1.0, 4, 3, 6.0, 0.5, 4.0, -1.5
    base = prepare_interaction(EwaldCoulombInteraction(g), dim, β / M, λ, L)
    scales = [0.0, 0.5, 1.0]
    systems = [
        System(
            NoPotential(), ScaledInteraction(base, α);
            N = 0, M, β, L, dim, λ, ensemble = GrandCanonical(μ; capacity = 1), seed = 900 + i,
        )
            for (i, α) in enumerate(scales)
    ]
    moves = [worm_moves(s) for s in systems]
    t = Tempering(systems, moves)
    thermalise!(t; steps = 8_000, swap_every = 20, executor = ThreadedEx())
    obs = [(; N = ParticleNumber(s)) for s in systems]
    measure!(t, obs; steps = 60_000, swap_every = 20, every = 5, executor = ThreadedEx())

    v_self = PIMC.interaction_self_energy(base)
    z_free = (L / sqrt(4 * π * λ * β))^dim
    for (i, α) in enumerate(scales)
        @test check_invariants(t[i])
        z1 = z_free * exp(β * (μ - α * v_self))
        exact_N = z1 / (1 + z1)
        @test agrees(estimate(obs[i].N), exact_N)
    end
    @test all(>(0.1), swap_rates(t))
    @test round_trips(t) > 0
end
