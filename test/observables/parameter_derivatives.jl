# Exact finite-M parameter derivatives (`FreeEnergyDerivative`, `ParameterDerivative`,
# `Parameter`, and the public extension hooks; ADR 0118, docs/derivations.md §33).
using PathIntegralMonteCarlo, Test
using LinearAlgebra: tr
using PathIntegralMonteCarlo:
    has_parameter_derivative, potential_parameter_derivative,
    potential_and_gradient_parameter_derivative!, hessian!, hessian_parameter_derivative!,
    pair_action, pair_action_derivative, pair_action_parameter_derivative,
    has_pair_action_mixed_derivative, pair_action_mixed_derivative,
    pair_gradient, pair_gradient_parameter_derivative,
    action_parameter_derivative, has_observable_derivative, observable_sample_and_derivative,
    prepare_interaction, observe!, pool!, potential, potential_and_gradient!,
    ChainFirst, ChainLast, HostLoop
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "lieb_liniger.jl"))
include(joinpath(@__DIR__, "..", "helpers", "contact.jl"))
include(joinpath(@__DIR__, "..", "helpers", "pair_potentials.jl"))

# Central finite difference helper.
central_diff(f, x, h) = (f(x + h) - f(x - h)) / (2h)

# Exact finite-M ln Z of N=2 bosons in HarmonicTrap(k) + HarmonicInteraction(κ) under
# Primitive, TakahashiImada, or Chin(α) (reusing the exact mode helpers from references.jl).
function exact_pair_lnZ(β, M, d; k = 1.0, κ = 1.0, action = Primitive())
    τ = β / M
    ω_cm = sqrt(k)
    ω_rel = sqrt(k + 2κ)
    if action isa Primitive
        cm = d * mode_lnz(periodic(M), τ, ω_cm)
        z1 = exp(d * mode_lnz(periodic(M), τ, ω_rel))
        z2 = exp(d * mode_lnz(antiperiodic(M), τ, ω_rel))
        return cm + log((z1 + z2) / 2)
    elseif action isa TakahashiImada
        cm = d * mode_lnz(periodic(M), τ, ti_frequency(τ, ω_cm))
        z1 = exp(d * mode_lnz(periodic(M), τ, ti_frequency(τ, ω_rel)))
        z2 = exp(d * mode_lnz(antiperiodic(M), τ, ti_frequency(τ, ω_rel)))
        return cm + log((z1 + z2) / 2)
    else
        α = action.α
        cm = d * chin_mode_lnz(chin_cell_angles(M, true), τ, ω_cm, α)
        z1 = exp(d * chin_mode_lnz(chin_cell_angles(M, true), τ, ω_rel, α))
        z2 = exp(d * chin_mode_lnz(chin_cell_angles(M, false), τ, ω_rel, α))
        return cm + log((z1 + z2) / 2)
    end
end

@testset "Unit checks: potential parameter derivatives vs finite differences" begin
    x = [0.35, -0.62]
    g_p, g_m, dg = zeros(2), zeros(2), zeros(2)
    ϵ = 1.0e-6

    # HarmonicTrap(k)
    k = 1.7
    V_h = HarmonicTrap(k)
    @test has_parameter_derivative(V_h)
    @test isapprox(potential_parameter_derivative(V_h, x), central_diff(kv -> potential(HarmonicTrap(kv), x), k, ϵ); rtol = 1.0e-9)
    dv = potential_and_gradient_parameter_derivative!(dg, V_h, x)
    @test dv === potential_parameter_derivative(V_h, x)
    potential_and_gradient!(g_p, HarmonicTrap(k + ϵ), x)
    potential_and_gradient!(g_m, HarmonicTrap(k - ϵ), x)
    @test isapprox(dg, (g_p .- g_m) ./ (2ϵ); rtol = 1.0e-9)

    # OpticalLattice (paired and unpaired, including depth = 0)
    for (angles, depth) in ((lattice_angles(1), 3.0), ([0.0, 2π / 3, 4π / 3], 2.5), (lattice_angles(1), 0.0))
        V_l = OpticalLattice(depth, angles; scale = 0.5)
        @test has_parameter_derivative(V_l)
        @test isapprox(potential_parameter_derivative(V_l, x), central_diff(dv0 -> potential(OpticalLattice(dv0, angles; scale = 0.5), x), depth, ϵ); rtol = 1.0e-9)
        dv = potential_and_gradient_parameter_derivative!(dg, V_l, x)
        @test isapprox(dv, potential_parameter_derivative(V_l, x); atol = 1.0e-14)
        potential_and_gradient!(g_p, OpticalLattice(depth + ϵ, angles; scale = 0.5), x)
        potential_and_gradient!(g_m, OpticalLattice(depth - ϵ, angles; scale = 0.5), x)
        @test isapprox(dg, (g_p .- g_m) ./ (2ϵ); rtol = 1.0e-9)
    end

    # StandingWaves (amplitude scale α at α = 1)
    V_sw = StandingWaves(2.5, (0:3) .* (π / 4))
    @test has_parameter_derivative(V_sw)
    @test isapprox(potential_parameter_derivative(V_sw, x), central_diff(a -> potential(StandingWaves(2.5 * a, (0:3) .* (π / 4)), x), 1.0, ϵ); rtol = 1.0e-9)
    dv = potential_and_gradient_parameter_derivative!(dg, V_sw, x)
    @test dv === potential_parameter_derivative(V_sw, x)
    potential_and_gradient!(g_p, StandingWaves(2.5 * (1 + ϵ), (0:3) .* (π / 4)), x)
    potential_and_gradient!(g_m, StandingWaves(2.5 * (1 - ϵ), (0:3) .* (π / 4)), x)
    @test isapprox(dg, (g_p .- g_m) ./ (2ϵ); rtol = 1.0e-9)

    # Hessian parameter derivatives (HarmonicTrap, OpticalLattice, StandingWaves)
    H_p, H_m, dH = zeros(2, 2), zeros(2, 2), zeros(2, 2)
    hessian_parameter_derivative!(dH, V_h, x)
    hessian!(H_p, HarmonicTrap(k + ϵ), x)
    hessian!(H_m, HarmonicTrap(k - ϵ), x)
    @test isapprox(dH, (H_p .- H_m) ./ (2ϵ); rtol = 1.0e-9)
    for (angles, depth) in ((lattice_angles(1), 3.0), ([0.0, 2π / 3, 4π / 3], 2.5), (lattice_angles(1), 0.0))
        hessian_parameter_derivative!(dH, OpticalLattice(depth, angles; scale = 0.5), x)
        hessian!(H_p, OpticalLattice(depth + ϵ, angles; scale = 0.5), x)
        hessian!(H_m, OpticalLattice(depth - ϵ, angles; scale = 0.5), x)
        @test isapprox(dH, (H_p .- H_m) ./ (2ϵ); rtol = 1.0e-8)
    end
    hessian_parameter_derivative!(dH, V_sw, x)
    hessian!(H_p, StandingWaves(2.5 * (1 + ϵ), (0:3) .* (π / 4)), x)
    hessian!(H_m, StandingWaves(2.5 * (1 - ϵ), (0:3) .* (π / 4)), x)
    @test isapprox(dH, (H_p .- H_m) ./ (2ϵ); rtol = 1.0e-9)

    @test !has_parameter_derivative(NoPotential())
end

@testset "Unit checks: interaction parameter and mixed derivatives vs finite differences" begin
    ϵ = 1.0e-6

    # HarmonicInteraction
    κ = 1.8
    U_h = HarmonicInteraction(κ)
    @test has_parameter_derivative(U_h) && has_pair_action_mixed_derivative(U_h)
    @test isapprox(pair_action_parameter_derivative(U_h, 0.3, 0.5, 0.04, 0.1, 0.5), central_diff(k -> pair_action(HarmonicInteraction(k), 0.3, 0.5, 0.04, 0.1, 0.5), κ, ϵ); rtol = 1.0e-9)
    @test isapprox(pair_action_mixed_derivative(U_h, 0.3, 0.5, 0.04, 0.1, 0.5), central_diff(k -> pair_action_derivative(HarmonicInteraction(k), 0.3, 0.5, 0.04, 0.1, 0.5), κ, ϵ); rtol = 1.0e-9)
    @test isapprox(pair_gradient_parameter_derivative(U_h, 0.3), central_diff(k -> pair_gradient(HarmonicInteraction(k), 0.3), κ, ϵ); rtol = 1.0e-9)

    # LiebLinigerInteraction (ordinary, crossing, and asymptotic z ≥ 8)
    for (g, rr, rr′, dd, τ) in ((1.5, 0.25, 0.36, 0.04, 0.1), (4.0, 0.01, 0.02, 0.09, 0.05), (25.0, 0.04, 0.09, 0.01, 0.2))
        U = LiebLinigerInteraction(g)
        @test has_parameter_derivative(U) && has_pair_action_mixed_derivative(U)
        @test isapprox(pair_action_parameter_derivative(U, rr, rr′, dd, τ, 0.5), central_diff(gv -> pair_action(LiebLinigerInteraction(gv), rr, rr′, dd, τ, 0.5), g, ϵ * g); rtol = 1.0e-7)
        @test isapprox(pair_action_mixed_derivative(U, rr, rr′, dd, τ, 0.5), central_diff(gv -> pair_action_derivative(LiebLinigerInteraction(gv), rr, rr′, dd, τ, 0.5), g, ϵ * g); rtol = 1.0e-6)
    end

    # ContactPropagator (∂/∂(ln a) and ∂²/(∂τ ∂(ln a))):
    # Up and Um have slightly shifted radial grids [a ± δa, rmax], so bilinear interpolation
    # adds O(Δr²) grid-shift error; at ngrid = 200 the agreement is ~1e-4.
    g0, τ, λ = 1.2, 0.05, 0.5
    lna = -2π / g0
    δ = 1.0e-4
    U0 = prepare_interaction(ContactInteraction(g0; rmax = 2.5, ngrid = 200, rtol = 1.0e-10), 2, τ, λ)
    Up = prepare_interaction(ContactInteraction(-2π / (lna + δ); rmax = 2.5, ngrid = 200, rtol = 1.0e-10), 2, τ, λ)
    Um = prepare_interaction(ContactInteraction(-2π / (lna - δ); rmax = 2.5, ngrid = 200, rtol = 1.0e-10), 2, τ, λ)
    @test has_parameter_derivative(U0) && has_pair_action_mixed_derivative(U0)
    rr, rr′, dd = 0.09, 0.16, 0.05
    du_an = pair_action_parameter_derivative(U0, rr, rr′, dd, τ, λ)
    du_fd = (pair_action(Up, rr, rr′, dd, τ, λ) - pair_action(Um, rr, rr′, dd, τ, λ)) / (2δ)
    @test isapprox(du_an, du_fd; rtol = 2.0e-4)
    d2u_an = pair_action_mixed_derivative(U0, rr, rr′, dd, τ, λ)
    d2u_fd = (pair_action_derivative(Up, rr, rr′, dd, τ, λ) - pair_action_derivative(Um, rr, rr′, dd, τ, λ)) / (2δ)
    @test isapprox(d2u_an, d2u_fd; rtol = 5.0e-4)

    # ScaledInteraction
    S = ScaledInteraction(HarmonicInteraction(2.0), 0.6)
    @test has_parameter_derivative(S) && has_pair_action_mixed_derivative(S)
    @test isapprox(pair_action_parameter_derivative(S, 0.3, 0.5, 0.04, 0.1, 0.5), pair_action(HarmonicInteraction(2.0), 0.3, 0.5, 0.04, 0.1, 0.5); rtol = 1.0e-14)
    @test isapprox(pair_action_mixed_derivative(S, 0.3, 0.5, 0.04, 0.1, 0.5), pair_action_derivative(HarmonicInteraction(2.0), 0.3, 0.5, 0.04, 0.1, 0.5); rtol = 1.0e-14)

    @test !has_parameter_derivative(NoInteraction())
    @test !has_parameter_derivative(HardRodInteraction(0.2))
end

@testset "Unit checks: Virial, CentroidVirial, and Ewald explicit derivatives vs finite differences" begin
    ϵ = 1.0e-6

    # Verify explicit ∂_θ A from observable_sample_and_derivative against finite differences
    # on pre-built (s0, sp, sm) triples sharing identical initial configurations.
    function check_fd_obs(s0, sp, sm, o0, op, om, param; rtol = 1.0e-6)
        A0, _, dA_an, _ = observable_sample_and_derivative(o0, s0, param)
        Ap, _, _, _ = observable_sample_and_derivative(op, sp, param)
        Am, _, _, _ = observable_sample_and_derivative(om, sm, param)
        dA_fd = (Ap - Am) / (2ϵ)
        @test isfinite(A0) && isfinite(dA_an)
        @test isapprox(dA_an, dA_fd; rtol, atol = 1.0e-8)
    end

    # VirialEnergy & CentroidVirialEnergy across Primitive, TakahashiImada, Chin (coupled & uncoupled)
    for act in (Primitive(), TakahashiImada(), Chin(; α = 0.12))
        # Potential derivative (uncoupled & coupled)
        for U in (NoInteraction(), HarmonicInteraction(1.3))
            s0, sp, sm = (
                System(HarmonicTrap(k), U; N = 3, M = 6, β = 1.0, L = 16.0, dim = 2, action = act, seed = 501, initial_extent = 1.5)
                    for k in (1.4, 1.4 + ϵ, 1.4 - ϵ)
            )
            check_fd_obs(s0, sp, sm, VirialEnergy(s0), VirialEnergy(sp), VirialEnergy(sm), Parameter.Potential)
            if !(act isa Chin)
                check_fd_obs(s0, sp, sm, CentroidVirialEnergy(s0), CentroidVirialEnergy(sp), CentroidVirialEnergy(sm), Parameter.Potential)
                check_fd_obs(s0, sp, sm, CentroidVirialEnergy(s0; window = 3), CentroidVirialEnergy(sp; window = 3), CentroidVirialEnergy(sm; window = 3), Parameter.Potential)
            end
        end
        # Interaction derivative (HarmonicInteraction)
        s0, sp, sm = (
            System(HarmonicTrap(1.2), HarmonicInteraction(κ); N = 3, M = 6, β = 1.0, L = 16.0, dim = 2, action = act, seed = 502, initial_extent = 1.5)
                for κ in (1.3, 1.3 + ϵ, 1.3 - ϵ)
        )
        check_fd_obs(s0, sp, sm, VirialEnergy(s0), VirialEnergy(sp), VirialEnergy(sm), Parameter.Interaction)
        if !(act isa Chin)
            check_fd_obs(s0, sp, sm, CentroidVirialEnergy(s0), CentroidVirialEnergy(sp), CentroidVirialEnergy(sm), Parameter.Interaction)
            check_fd_obs(s0, sp, sm, CentroidVirialEnergy(s0; window = 3), CentroidVirialEnergy(sp; window = 3), CentroidVirialEnergy(sm; window = 3), Parameter.Interaction)
        end
    end

    # LiebLinigerInteraction VirialEnergy derivative ∂_g v_vir
    let (s0, sp, sm) = (
            System(HarmonicTrap(1.0), LiebLinigerInteraction(g); N = 3, M = 6, β = 1.0, L = 16.0, dim = 1, seed = 503, initial_extent = 1.5)
                for g in (2.5, 2.5 + ϵ, 2.5 - ϵ)
        )
        check_fd_obs(s0, sp, sm, VirialEnergy(s0), VirialEnergy(sp), VirialEnergy(sm), Parameter.Interaction; rtol = 1.0e-5)
    end

    # EwaldCoulombInteraction (g): action derivative, ThermodynamicEnergy, CentroidVirialEnergy
    let (s0, sp, sm) = (
            System(NoPotential(), EwaldCoulombInteraction(g; tol = 1.0e-8); N = 3, M = 4, β = 1.0, L = 6.0, dim = 3, seed = 504, initial_extent = 2.0)
                for g in (1.7, 1.7 + ϵ, 1.7 - ϵ)
        )
        check_fd_obs(s0, sp, sm, ThermodynamicEnergy(s0), ThermodynamicEnergy(sp), ThermodynamicEnergy(sm), Parameter.Interaction)
        check_fd_obs(s0, sp, sm, CentroidVirialEnergy(s0), CentroidVirialEnergy(sp), CentroidVirialEnergy(sm), Parameter.Interaction)
        check_fd_obs(s0, sp, sm, CentroidVirialEnergy(s0; window = 2), CentroidVirialEnergy(sp; window = 2), CentroidVirialEnergy(sm; window = 2), Parameter.Interaction)
        # Since EwaldCoulomb action is linear in g, action_parameter_derivative == S_int / g, and
        # ∂_g E_th matches action_parameter_derivative / β for Primitive action (independent of τ).
        @test isapprox(
            action_parameter_derivative(s0, Parameter.Interaction) / 1.0,
            observable_sample_and_derivative(ThermodynamicEnergy(s0), s0, Parameter.Interaction)[3];
            rtol = 1.0e-12,
        )
    end

    # EwaldDipolarInteraction (D): both rcore = 0 (CentroidVirialEnergy) and rcore > 0 (ThermodynamicEnergy)
    let (s0, sp, sm) = (
            System(NoPotential(), EwaldDipolarInteraction(D; rcore = 0.0, tol = 1.0e-8); N = 3, M = 4, β = 1.0, L = 6.0, dim = 3, seed = 505, initial_extent = 2.0)
                for D in (0.8, 0.8 + ϵ, 0.8 - ϵ)
        )
        check_fd_obs(s0, sp, sm, ThermodynamicEnergy(s0), ThermodynamicEnergy(sp), ThermodynamicEnergy(sm), Parameter.Interaction)
        check_fd_obs(s0, sp, sm, CentroidVirialEnergy(s0), CentroidVirialEnergy(sp), CentroidVirialEnergy(sm), Parameter.Interaction)
    end
    let (s0, sp, sm) = (
            System(NoPotential(), EwaldDipolarInteraction(D; rcore = 0.1, tol = 1.0e-8); N = 2, M = 4, β = 1.0, L = 6.0, dim = 3, seed = 506, initial_extent = 2.5)
                for D in (0.8, 0.8 + ϵ, 0.8 - ϵ)
        )
        check_fd_obs(s0, sp, sm, ThermodynamicEnergy(s0), ThermodynamicEnergy(sp), ThermodynamicEnergy(sm), Parameter.Interaction)
    end

    # ScaledInteraction wrapping exact pair propagators (LiebLiniger for Virial, Contact for CentroidVirial)
    let U_ll = LiebLinigerInteraction(2.0),
            (s0, sp, sm) = (
            System(HarmonicTrap(1.0), ScaledInteraction(U_ll, α); N = 2, M = 6, β = 1.0, L = 16.0, dim = 1, seed = 507, initial_extent = 1.5)
                for α in (0.7, 0.7 + ϵ, 0.7 - ϵ)
        )
        check_fd_obs(s0, sp, sm, VirialEnergy(s0), VirialEnergy(sp), VirialEnergy(sm), Parameter.Interaction)
    end
    let U_ct = prepare_interaction(ContactInteraction(1.0; rmax = 2.5, ngrid = 40), 2, 1.0 / 6, 0.5),
            (s0, sp, sm) = (
            System(HarmonicTrap(1.0), ScaledInteraction(U_ct, α); N = 2, M = 6, β = 1.0, L = 16.0, dim = 2, seed = 509, initial_extent = 1.5)
                for α in (0.7, 0.7 + ϵ, 0.7 - ϵ)
        )
        check_fd_obs(s0, sp, sm, CentroidVirialEnergy(s0), CentroidVirialEnergy(sp), CentroidVirialEnergy(sm), Parameter.Interaction)
    end

    # OpticalLattice under TakahashiImada (CentroidVirialEnergy + Parameter.Potential)
    let (s0, sp, sm) = (
            System(OpticalLattice(d0, lattice_angles(1); scale = 0.5); N = 2, M = 6, β = 1.0, L = 4.0, dim = 2, action = TakahashiImada(), seed = 508, initial_extent = 1.0)
                for d0 in (2.5, 2.5 + ϵ, 2.5 - ϵ)
        )
        check_fd_obs(s0, sp, sm, CentroidVirialEnergy(s0), CentroidVirialEnergy(sp), CentroidVirialEnergy(sm), Parameter.Potential)
    end
end

@testset "Error validation" begin
    s_free = System(NoPotential(); N = 2, M = 8, β = 1.0, L = 4.0, dim = 2, seed = 1)
    @test_throws ArgumentError FreeEnergyDerivative(s_free; parameter = Parameter.Interaction)
    @test_throws ArgumentError FreeEnergyDerivative(s_free; parameter = Parameter.Potential)
    @test_throws ArgumentError FreeEnergyDerivative(s_free; parameter = Parameter.ChemicalPotential)

    s_rod0 = System(NoPotential(), ScaledInteraction(HardRodInteraction(0.2), 0.0); N = 2, M = 8, β = 1.0, L = 6.0, dim = 1, seed = 1)
    @test_throws ArgumentError FreeEnergyDerivative(s_rod0; parameter = Parameter.Interaction)

    s_contact = System(HarmonicTrap(1.0), ContactInteraction(1.0; rmax = 2.0, ngrid = 40); N = 2, M = 8, β = 1.0, L = 16.0, dim = 2, seed = 1, initial_extent = 2.0)
    @test_throws ArgumentError ParameterDerivative(s_contact, VirialEnergy(s_contact); parameter = Parameter.Interaction)
    @test_throws ArgumentError ParameterDerivative(s_contact, CentroidVirialEnergy(s_contact); parameter = Parameter.Interaction)
    # Parameter.Potential still works on ContactInteraction with VirialEnergy and CentroidVirialEnergy
    @test ParameterDerivative(s_contact, VirialEnergy(s_contact); parameter = Parameter.Potential) isa ParameterDerivative
    @test ParameterDerivative(s_contact, CentroidVirialEnergy(s_contact); parameter = Parameter.Potential) isa ParameterDerivative

    s_ll = System(HarmonicTrap(1.0), LiebLinigerInteraction(2.0); N = 2, M = 8, β = 1.0, L = 16.0, dim = 1, seed = 1, initial_extent = 2.0)
    @test ParameterDerivative(s_ll, VirialEnergy(s_ll); parameter = Parameter.Interaction) isa ParameterDerivative
    @test_throws ArgumentError ParameterDerivative(s_ll, CentroidVirialEnergy(s_ll); parameter = Parameter.Interaction)

    s_pair = System(HarmonicTrap(1.0), HarmonicInteraction(1.0); N = 2, M = 8, β = 1.0, L = 16.0, seed = 1, initial_extent = 2.0)
    @test_throws ArgumentError ParameterDerivative(s_pair, Density(s_pair); parameter = Parameter.Interaction)

    s_chin = System(HarmonicTrap(1.0), HarmonicInteraction(1.0); N = 2, M = 8, β = 1.0, L = 16.0, action = Chin(; α = 0.2), seed = 1, initial_extent = 2.0)
    @test_throws ArgumentError ParameterDerivative(s_chin, RotationalSuperfluidFraction(s_chin; rmax = 4.0); parameter = Parameter.Interaction)
end

@testset "Exact finite-M PIMC parameter derivatives" begin
    pulls = Float64[]
    function record_pull(est, exact, label)
        z = (est.mean - exact) / est.error
        @test abs(z) < 4.5
        push!(pulls, z)
        return z
    end

    # 1. Primitive 2D interacting harmonic pair (N=2, M=8, β=1.0, κ=1.5):
    #    ∂F/∂κ, ∂F/∂k, ∂E/∂κ, ∂⟨r²⟩/∂κ, ∂f_exch/∂κ
    let β = 1.0, M = 8, d = 2, κ = 1.5, k = 1.0, ϵ = 1.0e-5
        s = System(HarmonicTrap(k), HarmonicInteraction(κ); N = 2, M, β, L = 16.0, dim = d, seed = 401, initial_extent = 2.0)
        moves = canonical_moves(s)
        dF_κ = FreeEnergyDerivative(s; parameter = Parameter.Interaction)
        dF_k = FreeEnergyDerivative(s; parameter = Parameter.Potential)
        dE_κ = ParameterDerivative(s, ThermodynamicEnergy(s); parameter = Parameter.Interaction)
        dr2_κ = ParameterDerivative(s, PairDistance(s; rmax = 6.0); parameter = Parameter.Interaction)
        dex_κ = ParameterDerivative(s, PermutationCycles(s); parameter = Parameter.Interaction)
        obs = (dF_κ, dF_k, dE_κ, dr2_κ, dex_κ)
        thermalise!(s, moves; steps = 20_000)
        measure!(s, moves, obs; steps = 200_000, every = 10)

        ex_dF_κ = -central_diff(kv -> exact_pair_lnZ(β, M, d; k, κ = kv), κ, ϵ) / β
        ex_dF_k = -central_diff(kv -> exact_pair_lnZ(β, M, d; k = kv, κ), k, ϵ) / β
        ex_dE_κ = central_diff(kv -> pair_bosons(β, M, d, 2; κ = kv)[1], κ, ϵ)
        ex_dr2_κ = central_diff(kv -> pair_bosons(β, M, d, 2; κ = kv)[2], κ, ϵ)
        ex_dex_κ = central_diff(kv -> pair_bosons(β, M, d, 2; κ = kv)[3], κ, ϵ)

        record_pull(estimate(dF_κ), ex_dF_κ, "prim dF/dκ")
        record_pull(estimate(dF_k), ex_dF_k, "prim dF/dk")
        record_pull(estimate(dE_κ), ex_dE_κ, "prim dE/dκ")
        record_pull(estimate(dr2_κ), ex_dr2_κ, "prim dr2/dκ")
        record_pull(estimate(dex_κ), ex_dex_κ, "prim dexch/dκ")
    end

    # 2. Takahashi-Imada & Chin coupled-force 2D harmonic pair (N=2, M=8, β=1.0, κ=1.5):
    #    tests force derivatives ∂_θ |F|² and shifted-bead PairDistance derivatives!
    for (act, seed) in ((TakahashiImada(), 402), (Chin(; α = 0.25), 403))
        β, M, d, κ, k, ϵ = 1.0, 8, 2, 1.5, 1.0, 1.0e-5
        s = System(HarmonicTrap(k), HarmonicInteraction(κ); N = 2, M, β, L = 16.0, dim = d, action = act, seed, initial_extent = 2.0)
        moves = canonical_moves(s)
        dF_κ = FreeEnergyDerivative(s; parameter = Parameter.Interaction)
        dF_k = FreeEnergyDerivative(s; parameter = Parameter.Potential)
        dE_κ = ParameterDerivative(s, ThermodynamicEnergy(s); parameter = Parameter.Interaction)
        dr2_κ = ParameterDerivative(s, PairDistance(s; rmax = 6.0); parameter = Parameter.Interaction)
        thermalise!(s, moves; steps = 20_000)
        measure!(s, moves, (dF_κ, dF_k, dE_κ, dr2_κ); steps = 200_000, every = 10)

        ex_dF_κ = -central_diff(kv -> exact_pair_lnZ(β, M, d; k, κ = kv, action = act), κ, ϵ) / β
        ex_dF_k = -central_diff(kv -> exact_pair_lnZ(β, M, d; k = kv, κ, action = act), k, ϵ) / β
        ex_dE_κ = act isa TakahashiImada ?
            central_diff(kv -> ti_pair_bosons(β, M, d, 2; κ = kv)[1], κ, ϵ) :
            central_diff(kv -> chin_pair_bosons(β, M, d, 2, act.α; κ = kv)[1], κ, ϵ)
        ex_dr2_κ = act isa TakahashiImada ?
            central_diff(kv -> ti_pair_r2(β, M, d; κ = kv, bosons = true), κ, ϵ) :
            central_diff(kv -> chin_pair_r2(β, M, d, act.α; κ = kv, bosons = true), κ, ϵ)

        record_pull(estimate(dF_κ), ex_dF_κ, "$(typeof(act)) dF/dκ")
        record_pull(estimate(dF_k), ex_dF_k, "$(typeof(act)) dF/dk")
        record_pull(estimate(dE_κ), ex_dE_κ, "$(typeof(act)) dE/dκ")
        record_pull(estimate(dr2_κ), ex_dr2_κ, "$(typeof(act)) dr2/dκ")
    end

    # 3. 1D Lieb-Liniger ring (N=2, M=8, β=2.0, L=4.0, g=2.0): exact 1D Tan contact ∂F/∂g and ∂E/∂g
    let β = 2.0, M = 8, L = 4.0, g = 2.0, ϵ = 1.0e-5
        s = System(NoPotential(), LiebLinigerInteraction(g); N = 2, M, β, L, dim = 1, seed = 404)
        moves = canonical_moves(s)
        dF_g = FreeEnergyDerivative(s; parameter = Parameter.Interaction)
        dE_g = ParameterDerivative(s, ThermodynamicEnergy(s); parameter = Parameter.Interaction)
        thermalise!(s, moves; steps = 20_000)
        measure!(s, moves, (dF_g, dE_g); steps = 200_000, every = 10)

        ex_dF_g = -central_diff(gv -> log(ring_pair(gv, β, L; λ = 0.5).Z), g, ϵ) / β
        ex_dE_g = central_diff(gv -> ring_pair(gv, β, L; λ = 0.5).energy, g, ϵ)

        record_pull(estimate(dF_g), ex_dF_g, "LL dF/dg (1D Tan contact)")
        record_pull(estimate(dE_g), ex_dE_g, "LL dE/dg")
    end

    # 4. 2D ContactInteraction in a harmonic trap (N=2, M=12, β=1.0, g0=1.2): exact fixed-M
    # 2D radial transfer-matrix check of 2D Tan contact ∂F_M/∂(ln a) using `swave_kernel_2d`.
    let β = 1.0, M = 12, g0 = 1.2, rmax = 2.5, ngrid = 160, ϵ = 2.0e-4
        τ = β / M
        U = ContactInteraction(g0; rmax, ngrid)
        s = System(HarmonicTrap(1.0), U; N = 2, M, β, L = 16.0, λ = 0.5, seed = 405, initial_extent = 2.0)
        moves = canonical_moves(s)
        dF_lna = FreeEnergyDerivative(s; parameter = Parameter.Interaction)
        thermalise!(s, moves; steps = 20_000)
        measure!(s, moves, (dF_lna,); steps = 200_000, every = 10)

        # Exact fixed-M relative partition function Z_rel^(M)(ln a) = tr(K_0(ln a)^M) + Z_{m ≥ 2 even}^(M)
        lna = -2π / g0
        R_grid, n_r, n_θ = 9.0, 120, 64
        Z_free_bos = 0.5 * (exp(2 * mode_lnz(periodic(M), τ, 1.0)) + exp(2 * mode_lnz(antiperiodic(M), τ, 1.0)))
        Z_higher_even = Z_free_bos - tr(swave_kernel_2d(NoInteraction(), τ, 0.0, R_grid, n_r, n_θ)^M)
        function fixedM_rel_lnZ(la)
            Up = prepare_interaction(ContactInteraction(-2π / la; rmax, ngrid, rtol = 1.0e-10), 2, τ, 0.5)
            K0 = swave_kernel_2d(Up, τ, exp(la), R_grid, n_r, n_θ)
            return log(tr(K0^M) + Z_higher_even)
        end
        ex_dF_lna = -central_diff(fixedM_rel_lnZ, lna, ϵ) / β
        record_pull(estimate(dF_lna), ex_dF_lna, "2D contact fixed-M dF/d(ln a)")
    end

    # 4b. VirialEnergy and CentroidVirialEnergy (full-cycle and windowed) ParameterDerivative
    let β = 1.0, M = 8, d = 2, κ = 1.5, ϵ = 1.0e-5
        for (act, name, seed) in ((Primitive(), "Prim", 412), (TakahashiImada(), "TI", 413), (Chin(; α = 0.0), "Chin", 414))
            s = System(HarmonicTrap(1.0), HarmonicInteraction(κ); N = 2, M, β, L = 16.0, dim = d, action = act, seed, initial_extent = 2.0)
            moves = canonical_moves(s)
            dEvir_κ = ParameterDerivative(s, VirialEnergy(s); parameter = Parameter.Interaction)
            dEvir_k = ParameterDerivative(s, VirialEnergy(s); parameter = Parameter.Potential)
            obs = act isa Chin ?
                (dEvir_κ, dEvir_k) :
                (
                    dEvir_κ, dEvir_k,
                    ParameterDerivative(s, CentroidVirialEnergy(s); parameter = Parameter.Interaction),
                    ParameterDerivative(s, CentroidVirialEnergy(s; window = 3); parameter = Parameter.Potential),
                )
            thermalise!(s, moves; steps = 20_000)
            measure!(s, moves, obs; steps = 150_000, every = 10)

            E_fn(k0, κ0) = -central_diff(b -> exact_pair_lnZ(b, M, d; k = k0, κ = κ0, action = act), β, ϵ)
            ex_dE_κ = central_diff(κ0 -> E_fn(1.0, κ0), κ, ϵ)
            ex_dE_k = central_diff(k0 -> E_fn(k0, κ), 1.0, ϵ)
            record_pull(estimate(obs[1]), ex_dE_κ, "$name Virial dE/dκ")
            record_pull(estimate(obs[2]), ex_dE_k, "$name Virial dE/dk")
            if !(act isa Chin)
                record_pull(estimate(obs[3]), ex_dE_κ, "$name CentroidVirial dE/dκ")
                record_pull(estimate(obs[4]), ex_dE_k, "$name WindowedCentroidVirial dE/dk")
            end
        end
    end

    # 5. GrandCanonical harmonic pair (Parameter.ChemicalPotential): ∂Ω/∂μ = -⟨N⟩, ∂⟨N⟩/∂μ, ∂⟨E⟩/∂μ
    let β = 1.0, M = 8, d = 2, κ = 0.5, μ = 1.0, cap = 6, ϵ = 1.0e-5
        s = System(
            HarmonicTrap(1.0), HarmonicInteraction(κ); N = 2, M, β, L = 14.0, dim = d, seed = 406,
            initial_extent = 2.0, ensemble = GrandCanonical(μ; capacity = cap),
        )
        moves = worm_moves(s)
        dΩ_μ = FreeEnergyDerivative(s; parameter = Parameter.ChemicalPotential)
        dN_μ = ParameterDerivative(s, ParticleNumber(s); parameter = Parameter.ChemicalPotential)
        dE_μ = ParameterDerivative(s, ThermodynamicEnergy(s); parameter = Parameter.ChemicalPotential)
        thermalise!(s, moves; steps = 20_000)
        measure!(s, moves, (dΩ_μ, dN_μ, dE_μ); steps = 200_000, every = 10)

        Z, E = pair_ladder(β, M, d, cap; κ)
        gc0 = grand_canonical_moments(Z, E, β, μ; V = 1.0)
        ex_dΩ_μ = -gc0.N
        ex_dN_μ = central_diff(m -> grand_canonical_moments(Z, E, β, m; V = 1.0).N, μ, ϵ)
        ex_dE_μ = central_diff(m -> grand_canonical_moments(Z, E, β, m; V = 1.0).energy, μ, ϵ)

        record_pull(estimate(dΩ_μ), ex_dΩ_μ, "GC dΩ/dμ")
        record_pull(estimate(dN_μ), ex_dN_μ, "GC dN/dμ")
        record_pull(estimate(dE_μ), ex_dE_μ, "GC dE/dμ")
    end

    # 6. ScaledInteraction thermodynamic-integration derivative ∂F/∂scale
    let β = 1.0, M = 8, d = 2, κ0 = 2.0, α = 0.75, ϵ = 1.0e-5
        s = System(HarmonicTrap(1.0), ScaledInteraction(HarmonicInteraction(κ0), α); N = 2, M, β, L = 16.0, dim = d, seed = 407, initial_extent = 2.0)
        moves = canonical_moves(s)
        dF_α = FreeEnergyDerivative(s; parameter = Parameter.Interaction)
        thermalise!(s, moves; steps = 20_000)
        measure!(s, moves, (dF_α,); steps = 150_000, every = 10)

        ex_dF_α = -central_diff(a -> exact_pair_lnZ(β, M, d; k = 1.0, κ = a * κ0), α, ϵ) / β
        record_pull(estimate(dF_α), ex_dF_α, "ScaledInteraction dF/dα")
    end

    @test allunique(pulls)
    @test unbiased(pulls)
    @test calibrated(pulls)
end

@testset "Replicas, pooling, and state_io round-trip" begin
    s = System(HarmonicTrap(1.0), HarmonicInteraction(1.5); N = 2, M = 8, β = 1.0, L = 16.0, seed = 410, initial_extent = 2.0)
    moves = canonical_moves(s)
    r_serial = Replicas(s, moves; count = 2, executor = SerialEx())
    r_threaded = Replicas(s, moves; count = 2, executor = ThreadedEx())
    thermalise!(r_serial; steps = 1_000, executor = SerialEx())
    thermalise!(r_threaded; steps = 1_000, executor = ThreadedEx())
    obs_serial = (FreeEnergyDerivative(s), ParameterDerivative(s, ThermodynamicEnergy(s)))
    obs_threaded = (FreeEnergyDerivative(s), ParameterDerivative(s, ThermodynamicEnergy(s)))
    measure!(r_serial, obs_serial; steps = 4_000, every = 10, executor = SerialEx())
    measure!(r_threaded, obs_threaded; steps = 4_000, every = 10, executor = ThreadedEx())
    @test estimate(obs_serial[1]) == estimate(obs_threaded[1])
    @test estimate(obs_serial[2]) == estimate(obs_threaded[2])
    @test replica_error(obs_serial[1]) == replica_error(obs_threaded[1])
    @test sample_count(obs_serial[1]) == sample_count(obs_serial[2]) == 800

    # state_io round-trip
    buf = IOBuffer()
    write_state(buf, s, moves, obs_serial)
    seekstart(buf)
    obs_in = (FreeEnergyDerivative(s), ParameterDerivative(s, ThermodynamicEnergy(s)))
    read_observables!(buf, obs_in)
    @test estimate(obs_in[1]) == estimate(obs_serial[1])
    @test estimate(obs_in[2]) == estimate(obs_serial[2])
end

@testset "Chains and KernelEx(HostLoop())" begin
    s = System(HarmonicTrap(1.0), HarmonicInteraction(1.5); N = 2, M = 8, β = 1.0, L = 16.0, seed = 420, initial_extent = 2.0)
    moves = canonical_moves(s)
    ex_first = KernelEx(HostLoop(); layout = ChainFirst())
    ex_last = KernelEx(HostLoop(); layout = ChainLast())
    r_first = Replicas(s, moves; count = 4, executor = ex_first)
    r_last = Replicas(s, moves; count = 4, executor = ex_last)
    thermalise!(r_first; steps = 2_000, executor = ex_first)
    thermalise!(r_last; steps = 2_000, executor = ex_last)
    obs_first = (
        FreeEnergyDerivative(s; parameter = Parameter.Interaction),
        ParameterDerivative(s, VirialEnergy(s); parameter = Parameter.Interaction),
        ParameterDerivative(s, CentroidVirialEnergy(s; window = 3); parameter = Parameter.Potential),
    )
    obs_last = (
        FreeEnergyDerivative(s; parameter = Parameter.Interaction),
        ParameterDerivative(s, VirialEnergy(s); parameter = Parameter.Interaction),
        ParameterDerivative(s, CentroidVirialEnergy(s; window = 3); parameter = Parameter.Potential),
    )
    measure!(r_first, obs_first; steps = 8_000, every = 10, executor = ex_first)
    measure!(r_last, obs_last; steps = 8_000, every = 10, executor = ex_last)
    for i in 1:3
        @test isapprox(estimate(obs_first[i]).mean, estimate(obs_last[i]).mean; rtol = 1.0e-12)
        @test isapprox(estimate(obs_first[i]).error, estimate(obs_last[i]).error; rtol = 1.0e-12)
        @test sample_count(obs_first[i]) == sample_count(obs_last[i]) == 3_200
    end
end

struct CustomScalarRadius
    acc::PathIntegralMonteCarlo.BinningAccumulator{Vector{Float64}, Vector{Int}}
end
CustomScalarRadius() = CustomScalarRadius(PathIntegralMonteCarlo.BinningAccumulator())
PathIntegralMonteCarlo.has_observable_derivative(::CustomScalarRadius) = true
function PathIntegralMonteCarlo.observable_sample_and_derivative(::CustomScalarRadius, s::System, ::Parameter.T)
    r = positions(s)
    return (sum(abs2, r) / length(r), 1.0, 0.0, 0.0)
end

@testset "Accumulator-free ParameterDerivative targets, aliasing, validation, IO and custom observables" begin
    # 1. Simultaneous measurement of an observable and ParameterDerivative(s, obs) without aliasing
    s_a = System(HarmonicTrap(1.0), HarmonicInteraction(1.5); N = 2, M = 8, β = 1.0, L = 16.0, seed = 430, initial_extent = 2.0)
    moves_a = canonical_moves(s_a)
    E_cv = CentroidVirialEnergy(s_a; window = 3)
    dE_cv = ParameterDerivative(s_a, E_cv; parameter = Parameter.Potential)
    pd_obs = PairDistance(s_a; nbins = 200, rmax = 6.0)
    dpd = ParameterDerivative(s_a, pd_obs; parameter = Parameter.Interaction)
    cyc_obs = PermutationCycles(s_a)
    dcyc = ParameterDerivative(s_a, cyc_obs; parameter = Parameter.Interaction)
    thermalise!(s_a, moves_a; steps = 500)
    measure!(s_a, moves_a, (E_cv, dE_cv, pd_obs, dpd, cyc_obs, dcyc); steps = 2_000, every = 10)

    # Compare against separate runs (identical seed & moves) to verify zero aliasing.
    s_b = System(HarmonicTrap(1.0), HarmonicInteraction(1.5); N = 2, M = 8, β = 1.0, L = 16.0, seed = 430, initial_extent = 2.0)
    moves_b = canonical_moves(s_b)
    E_cv_ref = CentroidVirialEnergy(s_b; window = 3)
    pd_ref = PairDistance(s_b; nbins = 200, rmax = 6.0)
    cyc_ref = PermutationCycles(s_b)
    thermalise!(s_b, moves_b; steps = 500)
    measure!(s_b, moves_b, (E_cv_ref, pd_ref, cyc_ref); steps = 2_000, every = 10)
    @test estimate(E_cv) == estimate(E_cv_ref)
    @test estimate(pd_obs) == estimate(pd_ref)
    @test estimate(cyc_obs) == estimate(cyc_ref)

    # 2. Checkpoint size is compact (only the 4-channel HistogramAccumulator, no inner histograms)
    buf_th = IOBuffer()
    write_state(buf_th, (ParameterDerivative(s_a, ThermodynamicEnergy(s_a); parameter = Parameter.Interaction),))
    buf_pd = IOBuffer()
    write_state(buf_pd, (dpd,))
    buf_cv = IOBuffer()
    write_state(buf_cv, (dE_cv,))
    @test length(take!(buf_th)) == length(take!(buf_pd)) == length(take!(buf_cv))

    # 3. WindingSuperfluidFraction, PairDistance, CentroidVirialEnergy through save_state / load_state! / pool_state! / KernelEx(HostLoop())
    s_per = System(NoPotential(), LiebLinigerInteraction(1.5); N = 2, M = 6, β = 1.5, L = 4.0, dim = 1, seed = 431)
    moves_per = canonical_moves(s_per)
    wsf_obs = WindingSuperfluidFraction(s_per, Cells(8))
    dwsf = ParameterDerivative(s_per, wsf_obs; parameter = Parameter.Interaction)
    dwn = ParameterDerivative(s_per, WindingNumber(s_per; wmax = 12); parameter = Parameter.Interaction)
    dpd_per = ParameterDerivative(s_per, PairDistance(s_per; nbins = 100, rmax = 2.0); parameter = Parameter.Interaction)
    thermalise!(s_per, moves_per; steps = 500)
    measure!(s_per, moves_per, (wsf_obs, dwsf, dwn, dpd_per); steps = 2_000, every = 10)
    mktempdir() do dir
        path = joinpath(dir, "pd_state.bin")
        save_state(path, s_per, moves_per, (dwsf, dwn, dpd_per))
        dwsf_in = ParameterDerivative(s_per, WindingSuperfluidFraction(s_per); parameter = Parameter.Interaction)
        dwn_in = ParameterDerivative(s_per, WindingNumber(s_per; wmax = 2); parameter = Parameter.Interaction)
        dpd_in = ParameterDerivative(s_per, PairDistance(s_per; nbins = 10, rmax = 2.0); parameter = Parameter.Interaction)
        open(io -> read_observables!(io, (dwsf_in, dwn_in, dpd_in)), path, "r")
        @test estimate(dwsf_in) == estimate(dwsf)
        @test estimate(dwn_in) == estimate(dwn)
        @test estimate(dpd_in) == estimate(dpd_per)

        dwsf_pool = ParameterDerivative(s_per, WindingSuperfluidFraction(s_per); parameter = Parameter.Interaction)
        dwn_pool = ParameterDerivative(s_per, WindingNumber(s_per); parameter = Parameter.Interaction)
        dpd_pool = ParameterDerivative(s_per, PairDistance(s_per); parameter = Parameter.Interaction)
        pool_state!((dwsf_pool, dwn_pool, dpd_pool), path)
        @test estimate(dwsf_pool) == estimate(dwsf)
        @test estimate(dwn_pool) == estimate(dwn)
        @test estimate(dpd_pool) == estimate(dpd_per)
    end

    ex = KernelEx(HostLoop(); layout = ChainFirst())
    r_per = Replicas(s_per, moves_per; count = 2, executor = ex)
    thermalise!(r_per; steps = 500, executor = ex)
    obs_per = (
        ParameterDerivative(s_per, WindingSuperfluidFraction(s_per, Cells(8)); parameter = Parameter.Interaction),
        ParameterDerivative(s_per, PairDistance(s_per; nbins = 100, rmax = 2.0); parameter = Parameter.Interaction),
    )
    measure!(r_per, obs_per; steps = 2_000, every = 10, executor = ex)
    @test sample_count(obs_per[1]) == sample_count(obs_per[2]) == 400
    @test isfinite(estimate(obs_per[1]).mean) && isfinite(estimate(obs_per[2]).mean)

    # 4. check_observable catches mismatched systems at measure! time and pool! rejects mismatched targets
    s_trap_1d = System(HarmonicTrap(1.0), HarmonicInteraction(1.5); N = 2, M = 8, β = 1.0, L = 16.0, dim = 1, seed = 432, initial_extent = 2.0)
    s_trap_n1 = System(HarmonicTrap(1.0), HarmonicInteraction(1.5); N = 1, M = 8, β = 1.0, L = 16.0, dim = 2, seed = 433, initial_extent = 2.0)
    s_trap_m6 = System(HarmonicTrap(1.0), HarmonicInteraction(1.5); N = 2, M = 6, β = 1.0, L = 16.0, dim = 2, seed = 434, initial_extent = 2.0)
    s_trap_chin = System(HarmonicTrap(1.0), HarmonicInteraction(1.5); N = 2, M = 8, β = 1.0, L = 16.0, dim = 2, action = Chin(; α = 0.2), seed = 435, initial_extent = 2.0)
    s_free_2d = System(NoPotential(), HarmonicInteraction(1.5); N = 2, M = 8, β = 1.0, L = 16.0, dim = 2, seed = 436)
    @test_throws ArgumentError measure!(s_free_2d, canonical_moves(s_free_2d), (ParameterDerivative(s_a, VirialEnergy(s_a); parameter = Parameter.Interaction),); steps = 10)
    @test_throws ArgumentError measure!(s_a, moves_a, (ParameterDerivative(s_free_2d, WindingSuperfluidFraction(s_free_2d); parameter = Parameter.Interaction),); steps = 10)
    @test_throws ArgumentError measure!(s_trap_m6, canonical_moves(s_trap_m6), (dE_cv,); steps = 10)
    @test_throws ArgumentError measure!(s_trap_chin, canonical_moves(s_trap_chin), (dE_cv,); steps = 10)
    @test_throws ArgumentError measure!(s_trap_n1, canonical_moves(s_trap_n1), (dpd,); steps = 10)
    @test_throws ArgumentError measure!(s_trap_1d, canonical_moves(s_trap_1d), (ParameterDerivative(s_a, RotationalSuperfluidFraction(s_a; rmax = 4.0); parameter = Parameter.Potential),); steps = 10)

    @test_throws ArgumentError pool!(
        ParameterDerivative(s_a, ThermodynamicEnergy(s_a); parameter = Parameter.Interaction),
        ParameterDerivative(s_a, ThermodynamicEnergy(s_a); parameter = Parameter.Potential),
    )
    @test_throws ArgumentError pool!(
        ParameterDerivative(s_a, ThermodynamicEnergy(s_a); parameter = Parameter.Interaction),
        ParameterDerivative(s_a, VirialEnergy(s_a); parameter = Parameter.Interaction),
    )
    @test_throws ArgumentError pool!(
        ParameterDerivative(s_a, CentroidVirialEnergy(s_a; window = 0); parameter = Parameter.Potential),
        ParameterDerivative(s_a, CentroidVirialEnergy(s_a; window = 3); parameter = Parameter.Potential),
    )

    # 5. Custom user observable via public has_observable_derivative / observable_sample_and_derivative
    s_u = System(HarmonicTrap(1.0), HarmonicInteraction(1.5); N = 2, M = 8, β = 1.0, L = 16.0, seed = 437, initial_extent = 2.0)
    moves_u = canonical_moves(s_u)
    custom = CustomScalarRadius()
    dcustom = ParameterDerivative(s_u, custom; parameter = Parameter.Interaction)
    thermalise!(s_u, moves_u; steps = 500)
    measure!(s_u, moves_u, (dcustom,); steps = 2_000, every = 10)
    est_u = estimate(dcustom)
    @test isfinite(est_u.mean) && est_u.error > 0
    @test sample_count(dcustom) == 200
    # Custom observable's own accumulator is never serialized by state_io (same byte count as built-in)
    buf_u = IOBuffer()
    write_state(buf_u, (dcustom,))
    bytes_u = take!(buf_u)
    dcustom_in = ParameterDerivative(s_u, CustomScalarRadius(); parameter = Parameter.Interaction)
    read_observables!(IOBuffer(bytes_u), (dcustom_in,))
    @test estimate(dcustom_in) == est_u
end
