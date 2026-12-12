using PIMC, Test
import PIMC: pair_action, pair_action_derivative

# Wrapper that forwards a finite-range interaction while keeping the default infinite range,
# disabling both worldline pruning and the linked cell list. Comparing against the wrapped
# interaction proves bit-identity of the cell-list neighbor search with the full O(N) scan.
struct UnprunedPair{I <: PIMC.AbstractInteraction} <: PIMC.AbstractInteraction
    U::I
end
pair_action(w::UnprunedPair, rr, rr′, dd, τ, λ) = pair_action(w.U, rr, rr′, dd, τ, λ)
pair_action_derivative(w::UnprunedPair, rr, rr′, dd, τ, λ) = pair_action_derivative(w.U, rr, rr′, dd, τ, λ)
PIMC.is_exact_propagator(w::UnprunedPair) = PIMC.is_exact_propagator(w.U)
PIMC.core_radius(w::UnprunedPair) = PIMC.core_radius(w.U)

function run_chain(s::System, moves; therm_steps::Int = 500, meas_steps::Int = 1_000, check_every::Int = 200)
    energy = ThermodynamicEnergy(s)
    @test PIMC.check_invariants(s)
    thermalise!(s, moves; steps = therm_steps)
    @test PIMC.check_invariants(s)
    nchunks = max(1, meas_steps ÷ check_every)
    for _ in 1:nchunks
        measure!(s, moves, (energy,); steps = check_every, every = 1)
        @test PIMC.check_invariants(s)
    end
    return (;
        positions = copy(positions(s)),
        permutation = collect(permutation(s)),
        N = nparticles(s),
        energy = first(estimate(energy)),
        attempts = map(attempts, moves),
        rates = map(acceptance_rate, moves),
    )
end

@testset "Uncached pairs (cache_pairs = false) match cached pairs bit-identically" begin
    U_contact = PIMC.prepare_interaction(ContactInteraction(2.0; rmax = 0.8, ngrid = 24), 2, 2.0 / 12, 0.5)
    U_hardcore = PairPotentialInteraction(HardCorePotential(0.25); rmax = 1.0, ngrid = 24)
    U_harm = HarmonicInteraction(0.5)

    scenarios = [
        (
            "canonical contact box",
            cp -> System(NoPotential(), U_contact; N = 16, M = 12, β = 2.0, L = 12.0, dim = 2, λ = 0.5, seed = 101, cache_pairs = cp),
            s -> canonical_moves(s),
        ),
        (
            "worm contact box",
            cp -> System(NoPotential(), U_contact; N = 12, M = 12, β = 2.0, L = 10.0, dim = 2, λ = 0.5, seed = 102, cache_pairs = cp),
            s -> worm_moves(s),
        ),
        (
            "grand-canonical contact box",
            cp -> System(
                NoPotential(), U_contact; N = 10, M = 12, β = 2.0, L = 8.0, dim = 2, λ = 0.5, seed = 103,
                ensemble = GrandCanonical(0.5; capacity = 30), cache_pairs = cp,
            ),
            s -> (Displace(1.0), Reshape(6), OpenClose(8; sector_weight = 0.3), AdvanceRecede(4), Swap(6)),
        ),
        (
            "Takahashi-Imada harmonic canonical",
            cp -> System(
                HarmonicTrap(1.0), U_harm; N = 4, M = 8, β = 1.0, L = 12.0, dim = 2, λ = 0.5, seed = 104,
                action = TakahashiImada(), cache_pairs = cp,
            ),
            s -> canonical_moves(s),
        ),
        (
            "Takahashi-Imada harmonic grand-canonical",
            cp -> System(
                HarmonicTrap(1.0), U_harm; N = 3, M = 8, β = 1.0, L = 12.0, dim = 2, λ = 0.5, seed = 105,
                action = TakahashiImada(), ensemble = GrandCanonical(1.0; capacity = 8), cache_pairs = cp,
            ),
            s -> (Displace(1.0), Reshape(4), OpenClose(4; sector_weight = 0.5), AdvanceRecede(2), Swap(4)),
        ),
        (
            "3D hard-core pair potential",
            cp -> System(
                NoPotential(), U_hardcore; N = 12, M = 10, β = 1.5, L = 8.0, dim = 3, λ = 0.5, seed = 106,
                cache_pairs = cp,
            ),
            s -> canonical_moves(s),
        ),
        (
            "unpruned harmonic worm",
            cp -> System(
                HarmonicTrap(1.0), U_harm; N = 5, M = 10, β = 1.5, L = 12.0, dim = 2, λ = 0.5, seed = 107,
                cache_pairs = cp,
            ),
            s -> worm_moves(s),
        ),
    ]

    @testset "$name" for (name, build, mk_moves) in scenarios
        s_cached = build(true)
        s_uncached = build(false)
        res_cached = run_chain(s_cached, mk_moves(s_cached); therm_steps = 400, meas_steps = 800, check_every = 200)
        res_uncached = run_chain(s_uncached, mk_moves(s_uncached); therm_steps = 400, meas_steps = 800, check_every = 200)
        @test res_uncached.positions == res_cached.positions
        @test res_uncached.permutation == res_cached.permutation
        @test res_uncached.N == res_cached.N
        @test res_uncached.attempts == res_cached.attempts
        @test res_uncached.rates == res_cached.rates
        @test isapprox(res_uncached.energy, res_cached.energy; rtol = 1.0e-12, atol = 1.0e-12)
    end
end

@testset "Linked cell list matches O(N) brute-force scan bit-identically in 1D, 2D, and 3D" begin
    # 1D: large box L = 30, short range rmax = 0.8 so ncells >> 2k + 1.
    @testset "1D canonical and grand-canonical (cache_pairs = $cp)" for cp in (true, false)
        U1 = PIMC.prepare_interaction(PairPotentialInteraction(HardCorePotential(0.15); rmax = 0.8, ngrid = 24), 1, 1.0 / 10, 0.5)
        s_cell = System(
            NoPotential(), U1; N = 24, M = 10, β = 1.0, L = 30.0, dim = 1, λ = 0.5, seed = 201,
            ensemble = GrandCanonical(0.2; capacity = 48), cache_pairs = cp,
        )
        s_brute = System(
            NoPotential(), UnprunedPair(U1); N = 24, M = 10, β = 1.0, L = 30.0, dim = 1, λ = 0.5, seed = 201,
            ensemble = GrandCanonical(0.2; capacity = 48), cache_pairs = cp,
        )
        mk_moves() = (Displace(1.0), Reshape(4), OpenClose(6; sector_weight = 0.4), AdvanceRecede(3), Swap(4))
        r_cell = run_chain(s_cell, mk_moves(); therm_steps = 300, meas_steps = 600, check_every = 200)
        r_brute = run_chain(s_brute, mk_moves(); therm_steps = 300, meas_steps = 600, check_every = 200)
        @test r_cell == r_brute
    end

    # 2D: L = 24, N = 48, rmax = 0.8 so ncells = 16 and 2k + 1 < 16 (cell list active).
    @testset "2D canonical, worm, and grand-canonical (cache_pairs = $cp)" for cp in (true, false)
        U2 = PIMC.prepare_interaction(ContactInteraction(2.0; rmax = 0.8, ngrid = 24), 2, 1.0 / 10, 0.5)
        for (label, ens, mk_moves) in (
                ("canonical", Canonical(), () -> (Displace(0.8; weight = 2), Reshape(4), Permute(4))),
                # Swap uses a 6σ cell-list cutoff when the cell list is active (ADR 0100), so
                # bit-identity against UnprunedPair is tested on the remaining worm moves here.
                ("worm", Canonical(), () -> (Displace(0.8; weight = 2), Reshape(4), OpenClose(6; sector_weight = 0.4), AdvanceRecede(3))),
                (
                    "grand-canonical", GrandCanonical(0.3; capacity = 80),
                    () -> (Displace(0.8; weight = 2), Reshape(4), OpenClose(6; sector_weight = 0.4), AdvanceRecede(3)),
                ),
            )
            s_cell = System(NoPotential(), U2; N = 48, M = 10, β = 1.0, L = 24.0, dim = 2, λ = 0.5, seed = 202, ensemble = ens, cache_pairs = cp)
            s_brute = System(NoPotential(), UnprunedPair(U2); N = 48, M = 10, β = 1.0, L = 24.0, dim = 2, λ = 0.5, seed = 202, ensemble = ens, cache_pairs = cp)
            r_cell = run_chain(s_cell, mk_moves(); therm_steps = 300, meas_steps = 600, check_every = 200)
            r_brute = run_chain(s_brute, mk_moves(); therm_steps = 300, meas_steps = 600, check_every = 200)
            @test r_cell == r_brute
        end
    end

    # 3D: L = 24, N = 128, β = 0.5, rmax = 0.8 so ncells = 8 and 4 * (2k + 1)^3 <= ncells^3 (cell list active in 3D).
    @testset "3D canonical and worm (cache_pairs = $cp)" for cp in (true, false)
        U3 = PIMC.prepare_interaction(PairPotentialInteraction(HardCorePotential(0.2); rmax = 0.8, ngrid = 24), 3, 0.5 / 8, 0.5)
        for mk_moves in (
                () -> (Displace(0.8; weight = 2), Reshape(4), Permute(4)),
                () -> (Displace(0.8; weight = 2), Reshape(4), OpenClose(5; sector_weight = 0.4), AdvanceRecede(2)),
            )
            s_cell = System(NoPotential(), U3; N = 128, M = 8, β = 0.5, L = 24.0, dim = 3, λ = 0.5, seed = 203, cache_pairs = cp)
            s_brute = System(NoPotential(), UnprunedPair(U3); N = 128, M = 8, β = 0.5, L = 24.0, dim = 3, λ = 0.5, seed = 203, cache_pairs = cp)
            r_cell = run_chain(s_cell, mk_moves(); therm_steps = 150, meas_steps = 300, check_every = 150)
            r_brute = run_chain(s_brute, mk_moves(); therm_steps = 150, meas_steps = 300, check_every = 150)
            @test r_cell == r_brute
        end
    end
end

@testset "Large-N allocation smoke test" begin
    U = PIMC.prepare_interaction(ContactInteraction(1.0; rmax = 1.0, ngrid = 16), 2, 1.0 / 32, 0.5)
    # Warm up System constructor before measuring allocations.
    System(NoPotential(), U; N = 8, M = 32, β = 1.0, L = 10.0, dim = 2, λ = 0.5, seed = 1, cache_pairs = false)

    # N = 2048, M = 32: dense pairs + pair_trial would take ~2.15 GB; uncached takes < 20 MB.
    bytes_2k = @allocated s = System(NoPotential(), U; N = 2048, M = 32, β = 1.0, L = 90.0, dim = 2, λ = 0.5, seed = 301)
    @test bytes_2k < 20_000_000
    @test PIMC.check_invariants(s)
    moves = canonical_moves(s)
    energy = ThermodynamicEnergy(s)
    thermalise!(s, moves; steps = 200)
    measure!(s, moves, (energy,); steps = 200, every = 10)
    @test PIMC.check_invariants(s)
    @test isfinite(first(estimate(energy)))

    # N = 8192, M = 64: dense pairs + pair_trial would take ~69 GB; uncached takes < 60 MB.
    U64 = PIMC.prepare_interaction(ContactInteraction(1.0; rmax = 1.0, ngrid = 16), 2, 1.0 / 64, 0.5)
    bytes_8k = @allocated s8k = System(NoPotential(), U64; N = 8192, M = 64, β = 1.0, L = 180.0, dim = 2, λ = 0.5, seed = 302)
    @test bytes_8k < 60_000_000
    @test nparticles(s8k) == 8192
    @test nslices(s8k) == 64

    # NoInteraction accepts cache_pairs keyword cleanly.
    s_free = System(NoPotential(), NoInteraction(); N = 4, M = 8, β = 1.0, L = 10.0, seed = 303, cache_pairs = true)
    @test PIMC.check_invariants(s_free)
end
