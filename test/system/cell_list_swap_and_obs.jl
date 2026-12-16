using PathIntegralMonteCarlo, Test
import PathIntegralMonteCarlo: pair_action, pair_action_derivative, pair_virial, pair_action_virial,
    pair_gradient, pair_hessian, interaction_range, potential_range,
    is_exact_propagator, core_radius, has_virial, has_pair_action_virial,
    has_gradient, has_hessian

include(joinpath(@__DIR__, "..", "helpers", "references.jl"))

# Zero-valued interaction with a finite interaction_range, enabling the linked cell list on
# ideal bosons whose exact finite-M energy and cycle-length fractions are known analytically.
struct ZeroRangeInteraction <: PathIntegralMonteCarlo.AbstractInteraction
    rmax::Float64
end
pair_action(::ZeroRangeInteraction, rr, rr′, dd, τ, λ) = 0.0
pair_action_derivative(::ZeroRangeInteraction, rr, rr′, dd, τ, λ) = 0.0
pair_virial(::ZeroRangeInteraction, rr) = 0.0
interaction_range(u::ZeroRangeInteraction) = u.rmax
potential_range(u::ZeroRangeInteraction) = u.rmax
has_virial(::ZeroRangeInteraction) = true

# Smooth compactly supported pair potential U(r) = g (1 - r²/rc²)³ for r < rc, 0 otherwise,
# with exact gradient, virial, and Hessian for testing CellList-accelerated VirialEnergy
# (including Takahashi-Imada slice_force_scaling).
struct CompactBumpInteraction <: PathIntegralMonteCarlo.AbstractInteraction
    g::Float64
    rc::Float64
end
interaction_range(u::CompactBumpInteraction) = u.rc
potential_range(u::CompactBumpInteraction) = u.rc
has_virial(::CompactBumpInteraction) = true
has_gradient(::CompactBumpInteraction) = true
has_hessian(::CompactBumpInteraction) = true

function compact_bump(u::CompactBumpInteraction, rr::Float64)
    rc2 = u.rc^2
    rr >= rc2 && return 0.0
    t = 1.0 - rr / rc2
    return u.g * t^3
end
pair_action(u::CompactBumpInteraction, rr, rr′, dd, τ, λ) = -0.5 * τ * (compact_bump(u, rr) + compact_bump(u, rr′))
pair_action_derivative(u::CompactBumpInteraction, rr, rr′, dd, τ, λ) = -0.5 * (compact_bump(u, rr) + compact_bump(u, rr′))
function pair_virial(u::CompactBumpInteraction, rr::Float64)
    rc2 = u.rc^2
    rr >= rc2 && return 0.0
    t = 1.0 - rr / rc2
    # U(r) + r/2 * dU/dr = U(r) + rr * dU/d(rr) = g t^3 - 3 g (rr/rc^2) t^2
    return u.g * t^2 * (t - 3.0 * rr / rc2)
end
function pair_gradient(u::CompactBumpInteraction, rr::Float64)
    rc2 = u.rc^2
    rr >= rc2 && return 0.0
    t = 1.0 - rr / rc2
    # 2 dU/d(rr) = -6 g t^2 / rc^2
    return -6.0 * u.g * t^2 / rc2
end
function pair_hessian(u::CompactBumpInteraction, rr::Float64)
    rc2 = u.rc^2
    rr >= rc2 && return 0.0
    t = 1.0 - rr / rc2
    # d²U/dr² = 2 dU/d(rr) + 4 rr d²U/d(rr)²
    return (-6.0 * t^2 + 24.0 * (rr / rc2) * t) * u.g / rc2
end

# Wrapper that disables interaction_range pruning and the linked cell list while keeping
# identical pair actions, derivatives, virials, gradients, and Hessians.
struct UnprunedInteraction{I <: PathIntegralMonteCarlo.AbstractInteraction} <: PathIntegralMonteCarlo.AbstractInteraction
    U::I
end
pair_action(w::UnprunedInteraction, rr, rr′, dd, τ, λ) = pair_action(w.U, rr, rr′, dd, τ, λ)
pair_action_derivative(w::UnprunedInteraction, rr, rr′, dd, τ, λ) = pair_action_derivative(w.U, rr, rr′, dd, τ, λ)
pair_virial(w::UnprunedInteraction, rr) = pair_virial(w.U, rr)
pair_action_virial(w::UnprunedInteraction, rr, rr′, dd, τ, λ) = pair_action_virial(w.U, rr, rr′, dd, τ, λ)
pair_gradient(w::UnprunedInteraction, rr) = pair_gradient(w.U, rr)
pair_hessian(w::UnprunedInteraction, rr) = pair_hessian(w.U, rr)
is_exact_propagator(w::UnprunedInteraction) = is_exact_propagator(w.U)
core_radius(w::UnprunedInteraction) = core_radius(w.U)
has_virial(w::UnprunedInteraction) = has_virial(w.U)
has_pair_action_virial(w::UnprunedInteraction) = has_pair_action_virial(w.U)
has_gradient(w::UnprunedInteraction) = has_gradient(w.U)
has_hessian(w::UnprunedInteraction) = has_hessian(w.U)

@testset "CellList-guided Swap exact finite-M stationarity" begin
    # 1D and 2D ideal bosons in a harmonic trap with ZeroRangeInteraction(1.0) in a box large
    # enough that the 6σ Swap cutoff is active. Swap dominates the move weights so any detailed
    # balance error in candidate selection, reverse-membership rejection, or wrap-around
    # predecessor lookup biases both the energy and the permutation cycle distribution.
    @testset "$(dim)D harmonic trap (N = $N, M = $M, β = $β)" for (dim, N, M, β, L, m_swap) in (
            (1, 8, 12, 2.0, 48.0, 2),
            (2, 16, 12, 1.5, 40.0, 2),
        )
        U = ZeroRangeInteraction(1.0)
        s = System(HarmonicTrap(1.0), U; N, M, β, L, dim, λ = 0.5, seed = 700 + dim, cache_pairs = false)
        moves = (
            Displace(1.0; weight = 1.0),
            Reshape(3; weight = 4.0),
            OpenClose(6; weight = 4.0, sector_weight = 0.25),
            AdvanceRecede(3; weight = 4.0),
            Swap(m_swap; weight = 80.0),
        )
        thermalise!(s, moves; steps = 60_000)
        @test PathIntegralMonteCarlo.check_invariants(s)

        energy = ThermodynamicEnergy(s)
        virial = VirialEnergy(s)
        cycles = PermutationCycles(s)
        measure!(s, moves, (energy, virial, cycles); steps = 400_000, every = 10)
        @test PathIntegralMonteCarlo.check_invariants(s)

        # Swap dominates the G-sector move attempts and has non-trivial acceptance.
        sw = moves[5]
        @test attempts(sw) > 100_000
        @test acceptance_rate(sw) > 0.1

        E_exact, frac_exact = trapped_bosons(β, M, dim, N)
        E_est = estimate(energy)
        V_est = estimate(virial)
        C_est = distribution(cycles)

        @test abs(E_est.mean - E_exact) <= 3.5 * E_est.error
        @test abs(V_est.mean - E_exact) <= 3.5 * V_est.error
        # Fraction of particles in 1-cycles directly tests Swap's permutation stationarity.
        @test abs(C_est.mean[1] - frac_exact[1]) <= 3.5 * C_est.error[1]
        @test abs(C_est.mean[2] - frac_exact[2]) <= 3.5 * C_est.error[2]
    end

    @testset "Grand-canonical worm with CellList Swap preserves all invariants" begin
        U = PathIntegralMonteCarlo.prepare_interaction(ContactInteraction(1.5; rmax = 1.0, ngrid = 24), 2, 1.0 / 12, 0.5)
        s = System(
            NoPotential(), U; N = 48, M = 12, β = 1.0, L = 36.0, dim = 2, λ = 0.5, seed = 710,
            ensemble = GrandCanonical(0.2; capacity = 96), cache_pairs = false,
        )
        moves = (
            Displace(0.8; weight = 2.0),
            Reshape(4; weight = 4.0),
            OpenClose(6; weight = 6.0, sector_weight = 0.2),
            AdvanceRecede(3; weight = 4.0),
            Swap(2; weight = 40.0),
        )
        thermalise!(s, moves; steps = 10_000)
        @test PathIntegralMonteCarlo.check_invariants(s)
        energy = ThermodynamicEnergy(s)
        measure!(s, moves, (energy,); steps = 10_000, every = 20)
        @test PathIntegralMonteCarlo.check_invariants(s)
        @test attempts(moves[5]) > 1_000
    end
end

@testset "CellList-accelerated observables match O(N^2) brute force" begin
    @testset "ThermodynamicEnergy bit-identical in 1D, 2D, and 3D" begin
        cases = (
            (1, 32, 10, 1.0, 40.0, PathIntegralMonteCarlo.prepare_interaction(PairPotentialInteraction(HardCorePotential(0.15); rmax = 0.8, ngrid = 24), 1, 0.1, 0.5)),
            (2, 64, 10, 1.0, 30.0, PathIntegralMonteCarlo.prepare_interaction(ContactInteraction(2.0; rmax = 1.0, ngrid = 24), 2, 0.1, 0.5)),
            (3, 128, 8, 0.5, 24.0, PathIntegralMonteCarlo.prepare_interaction(PairPotentialInteraction(HardCorePotential(0.2); rmax = 0.8, ngrid = 24), 3, 0.5 / 8, 0.5)),
        )
        for (dim, N, M, β, L, U) in cases
            s_cell = System(NoPotential(), U; N, M, β, L, dim, λ = 0.5, seed = 800 + dim, cache_pairs = false)
            s_brute = System(NoPotential(), UnprunedInteraction(U); N, M, β, L, dim, λ = 0.5, seed = 800 + dim, cache_pairs = false)
            e_cell = ThermodynamicEnergy(s_cell)
            e_brute = ThermodynamicEnergy(s_brute)
            for _ in 1:2
                PathIntegralMonteCarlo.observe!(e_cell, s_cell)
                PathIntegralMonteCarlo.observe!(e_brute, s_brute)
            end
            @test first(estimate(e_cell)) === first(estimate(e_brute))
        end
    end

    @testset "VirialEnergy matches O(N^2) for Primitive and TakahashiImada" begin
        U_bump = CompactBumpInteraction(1.5, 1.2)
        for (action_name, act) in (("Primitive", Primitive()), ("TakahashiImada", TakahashiImada()))
            s_cell = System(
                HarmonicTrap(0.5), U_bump; N = 48, M = 8, β = 1.0, L = 32.0, dim = 2, λ = 0.5,
                action = act, seed = 810, initial_extent = 4.0, cache_pairs = false,
            )
            s_brute = System(
                HarmonicTrap(0.5), UnprunedInteraction(U_bump); N = 48, M = 8, β = 1.0, L = 32.0, dim = 2, λ = 0.5,
                action = act, seed = 810, initial_extent = 4.0, cache_pairs = false,
            )
            v_cell = VirialEnergy(s_cell)
            v_brute = VirialEnergy(s_brute)
            for _ in 1:2
                PathIntegralMonteCarlo.observe!(v_cell, s_cell)
                PathIntegralMonteCarlo.observe!(v_brute, s_brute)
            end
            @test isapprox(first(estimate(v_cell)), first(estimate(v_brute)); rtol = 1.0e-13, atol = 1.0e-13)
        end

        # Exact pair propagator with pair_action_virial (1D HardRodInteraction).
        U_rod = HardRodInteraction(0.2)
        s_cell = System(
            HarmonicTrap(0.5), U_rod; N = 24, M = 8, β = 1.0, L = 32.0, dim = 1, λ = 0.5,
            seed = 811, initial_extent = 4.0, cache_pairs = false,
        )
        s_brute = System(
            HarmonicTrap(0.5), UnprunedInteraction(U_rod); N = 24, M = 8, β = 1.0, L = 32.0, dim = 1, λ = 0.5,
            seed = 811, initial_extent = 4.0, cache_pairs = false,
        )
        v_cell = VirialEnergy(s_cell)
        v_brute = VirialEnergy(s_brute)
        for _ in 1:2
            PathIntegralMonteCarlo.observe!(v_cell, s_cell)
            PathIntegralMonteCarlo.observe!(v_brute, s_brute)
        end
        @test isapprox(first(estimate(v_cell)), first(estimate(v_brute)); rtol = 1.0e-13, atol = 1.0e-13)
    end
end

@testset "Zero allocations on CellList Swap and observables" begin
    U_bump = CompactBumpInteraction(1.5, 1.2)
    s = System(
        HarmonicTrap(0.5), U_bump; N = 64, M = 10, β = 1.0, L = 36.0, dim = 2, λ = 0.5,
        seed = 900, initial_extent = 4.0, cache_pairs = false,
    )
    energy = ThermodynamicEnergy(s)
    virial = VirialEnergy(s)
    PathIntegralMonteCarlo.observe!(energy, s)
    PathIntegralMonteCarlo.observe!(virial, s)
    @test (@allocated PathIntegralMonteCarlo.observe!(energy, s)) == 0
    @test (@allocated PathIntegralMonteCarlo.observe!(virial, s)) == 0

    moves = (
        Displace(0.8; weight = 1.0),
        Reshape(3; weight = 2.0),
        OpenClose(4; weight = 4.0, sector_weight = 0.2),
        AdvanceRecede(2; weight = 2.0),
        Swap(2; weight = 40.0),
    )
    thermalise!(s, moves; steps = 2_000)
    measure!(s, moves, (energy, virial); steps = 500, every = 50)
    allocs = @allocated measure!(s, moves, (energy, virial); steps = 500, every = 50)
    @test allocs == 0
end
