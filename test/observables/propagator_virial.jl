# Exact pair-product propagator virial and centroid virial energy estimators
# (ContactPropagator and PairPotentialPropagator): finite-difference gradient accuracy,
# outer boundary smoothness checks, exact finite-M agreement with ThermodynamicEnergy,
# and variance reduction.
using PathIntegralMonteCarlo, Test
using PathIntegralMonteCarlo: AbstractPairPotential, pair_potential, prepare_interaction, pair_action,
    pair_action_derivative, pair_action_virial, pair_action_gradients,
    has_virial, has_pair_action_virial, has_pair_action_gradients
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))

struct NoGradPairPropPotential <: AbstractPairPotential end
PathIntegralMonteCarlo.pair_potential(::NoGradPairPropPotential, r::Float64) = exp(-r^2)

function check_fd_gradients(U, r_vec, rp_vec, τ, λ; tol = 1.0e-6)
    dim = length(r_vec)
    rr = sum(abs2, r_vec)
    rr′ = sum(abs2, rp_vec)
    dd = sum(abs2, r_vec .- rp_vec)
    A, B, C = pair_action_gradients(U, rr, rr′, dd, τ, λ)
    grad_r = A .* r_vec .+ C .* rp_vec
    grad_rp = B .* rp_vec .+ C .* r_vec
    h = 1.0e-6
    fd_r = [
        (
            pair_action(U, sum(abs2, r_vec .+ h .* (1:dim .== k)), rr′, sum(abs2, r_vec .+ h .* (1:dim .== k) .- rp_vec), τ, λ) -
                pair_action(U, sum(abs2, r_vec .- h .* (1:dim .== k)), rr′, sum(abs2, r_vec .- h .* (1:dim .== k) .- rp_vec), τ, λ)
        ) / (2h) for k in 1:dim
    ]
    fd_rp = [
        (
            pair_action(U, rr, sum(abs2, rp_vec .+ h .* (1:dim .== k)), sum(abs2, r_vec .- (rp_vec .+ h .* (1:dim .== k))), τ, λ) -
                pair_action(U, rr, sum(abs2, rp_vec .- h .* (1:dim .== k)), sum(abs2, r_vec .- (rp_vec .- h .* (1:dim .== k))), τ, λ)
        ) / (2h) for k in 1:dim
    ]
    @test grad_r ≈ fd_r atol = tol rtol = tol
    @test grad_rp ≈ fd_rp atol = tol rtol = tol
    # Exact chain-rule check of ∂_α (-u(r + (α-1)δr, r′ + (α-1)δr′))|_{α=1}
    dr = [0.11 * (-1)^k for k in 1:dim]
    drp = [-0.07 * k for k in 1:dim]
    neg_u(α) = -pair_action(
        U, sum(abs2, r_vec .+ (α - 1) .* dr), sum(abs2, rp_vec .+ (α - 1) .* drp),
        sum(abs2, (r_vec .- rp_vec) .+ (α - 1) .* (dr .- drp)), τ, λ,
    )
    fd_alpha = (neg_u(1.0 + h) - neg_u(1.0 - h)) / (2h)
    analytic_alpha = -(sum(grad_r .* dr) + sum(grad_rp .* drp))
    @test analytic_alpha ≈ fd_alpha atol = tol rtol = tol
    # Consistency with pair_action_virial under uniform scaling (δr = r, δr′ = r′)
    hs = 1.0e-7
    scaled(s) = pair_action(U, s^2 * rr, s^2 * rr′, s^2 * dd, τ, λ)
    dscale = (scaled(exp(hs)) - scaled(exp(-hs))) / (2hs)
    @test pair_action_virial(U, rr, rr′, dd, τ, λ) ≈ -pair_action_derivative(U, rr, rr′, dd, τ, λ) - dscale / (2τ) atol = tol rtol = tol
    return nothing
end

@testset "Pair-action gradient finite-difference verification" begin
    # 2D ContactPropagator
    U_c = prepare_interaction(ContactInteraction(1.5; rmax = 2.5, ngrid = 80), 2, 0.05, 0.5)
    @test has_virial(U_c) && has_pair_action_virial(U_c) && has_pair_action_gradients(U_c)
    check_fd_gradients(U_c, [0.43, -0.27], [0.31, 0.52], 0.05, 0.5)
    check_fd_gradients(U_c, [0.5, 0.0], [0.6, 0.0], 0.05, 0.5) # collinear η = 0

    # 3D Aziz PairPotentialPropagator (ShiftedForce)
    U_a = prepare_interaction(
        PairPotentialInteraction(AzizPotential(); rmax = 3.5, ngrid = 64, nangle = 16, nsquare = 8, cutoff = CutoffMode.ShiftedForce),
        3, 0.025, 6.0596,
    )
    @test has_virial(U_a) && has_pair_action_virial(U_a) && has_pair_action_gradients(U_a)
    check_fd_gradients(U_a, [1.8, -1.2, 0.9], [1.5, -0.7, 1.4], 0.025, 6.0596)
    check_fd_gradients(U_a, [2.7, 0.0, 0.0], [2.9, 0.0, 0.0], 0.025, 6.0596) # collinear η = 0

    # 3D HardCore PairPotentialPropagator (hard-core wall factor + table)
    U_hc = prepare_interaction(
        PairPotentialInteraction(HardCorePotential(0.5); rmax = 2.5, ngrid = 48, nangle = 12, nsquare = 8),
        3, 0.05, 0.5,
    )
    check_fd_gradients(U_hc, [0.65, -0.42, 0.31], [0.58, -0.35, 0.44], 0.05, 0.5)

    # 1D HardCore PairPotentialPropagator
    U_hc1 = prepare_interaction(
        PairPotentialInteraction(HardCorePotential(0.3); rmax = 2.0, ngrid = 48, nangle = 4, nsquare = 6),
        1, 0.05, 0.5,
    )
    check_fd_gradients(U_hc1, [0.62], [0.74], 0.05, 0.5)

    # ScaledInteraction wrapper
    U_sc = ScaledInteraction(U_c, 0.4)
    @test has_virial(U_sc) && has_pair_action_virial(U_sc) && has_pair_action_gradients(U_sc)
    check_fd_gradients(U_sc, [0.43, -0.27], [0.31, 0.52], 0.05, 0.5)
end

@testset "Boundary discontinuity checks for pair propagators" begin
    # Hard-cut Aziz at rmax = 3.5 has a large jump at rmax and is rejected by virial estimators.
    L8 = (8 / 0.02198)^(1 / 3)
    U_hard = PairPotentialInteraction(AzizPotential(); rmax = 3.5, ngrid = 32, nangle = 12, nsquare = 6)
    s_hard = System(NoPotential(), U_hard; N = 4, M = 8, β = 0.5, L = L8, dim = 3, λ = 6.0596, seed = 1)
    @test_throws ArgumentError CentroidVirialEnergy(s_hard)

    # ShiftedForce requires has_gradient on the pair potential.
    @test_throws ArgumentError PairPotentialInteraction(NoGradPairPropPotential(); rmax = 3.0, cutoff = CutoffMode.ShiftedForce)

    # ShiftedForce Aziz vanishes continuously at rmax and is accepted.
    U_sf = PairPotentialInteraction(AzizPotential(); rmax = 3.5, ngrid = 32, nangle = 12, nsquare = 6, cutoff = CutoffMode.ShiftedForce)
    s_sf = System(NoPotential(), U_sf; N = 4, M = 8, β = 0.5, L = L8, dim = 3, λ = 6.0596, seed = 1)
    @test CentroidVirialEnergy(s_sf) isa CentroidVirialEnergy

    # ContactPropagator with too-small rmax throws; with vanishing boundary succeeds.
    s_c_bad = System(NoPotential(), ContactInteraction(1.0; rmax = 1.0, ngrid = 16); N = 2, M = 8, β = 1.0, L = 4.0, dim = 2, seed = 1)
    @test_throws ArgumentError CentroidVirialEnergy(s_c_bad)
    s_c_ok = System(NoPotential(), ContactInteraction(1.5; rmax = 2.0, ngrid = 48); N = 2, M = 16, β = 0.8, L = 4.5, dim = 2, seed = 1)
    @test CentroidVirialEnergy(s_c_ok) isa CentroidVirialEnergy
end

@testset "2D ContactPropagator: exact finite-M agreement (periodic box and harmonic trap)" begin
    # Periodic box across M = 8, 16 with permutations and winding
    for (idx, M) in enumerate((8, 16))
        s = System(NoPotential(), ContactInteraction(1.5; rmax = 2.2, ngrid = 80); N = 4, M, β = 0.8, L = 4.5, dim = 2, λ = 0.5, seed = 200 + idx)
        Et, Ec = sample!(
            s, canonical_moves(s), (ThermodynamicEnergy(s), CentroidVirialEnergy(s));
            thermalisation = 15_000, steps = 80_000, every = 4,
        )
        et, ec = estimate(Et), estimate(Ec)
        @test abs(ec.mean - et.mean) < 4 * hypot(ec.error, et.error)
        @test ec.error < et.error
    end

    # Harmonic trap: both VirialEnergy and CentroidVirialEnergy agree with ThermodynamicEnergy
    s_trap = System(HarmonicTrap(1.0), ContactInteraction(1.5; rmax = 2.5, ngrid = 80); N = 3, M = 16, β = 1.0, L = 16.0, dim = 2, λ = 0.5, seed = 210, initial_extent = 2.0)
    Et, Ev, Ec = sample!(
        s_trap, canonical_moves(s_trap), (ThermodynamicEnergy(s_trap), VirialEnergy(s_trap), CentroidVirialEnergy(s_trap));
        thermalisation = 15_000, steps = 80_000, every = 4,
    )
    et, ev, ec = estimate(Et), estimate(Ev), estimate(Ec)
    @test abs(ev.mean - et.mean) < 4 * hypot(ev.error, et.error)
    @test abs(ec.mean - et.mean) < 4 * hypot(ec.error, et.error)
    @test ec.error < et.error
end

@testset "3D PairPotentialPropagator: exact finite-M agreement (HardCore and bulk He-4 Aziz)" begin
    # 3D HardCorePotential: zero bias and large variance reduction
    U_hc = PairPotentialInteraction(HardCorePotential(0.5); rmax = 2.5, ngrid = 48, nangle = 12, nsquare = 8)
    s_hc = System(NoPotential(), U_hc; N = 4, M = 16, β = 0.8, L = 6.0, dim = 3, λ = 0.5, seed = 300)
    Et, Ec = sample!(
        s_hc, canonical_moves(s_hc), (ThermodynamicEnergy(s_hc), CentroidVirialEnergy(s_hc));
        thermalisation = 15_000, steps = 80_000, every = 4,
    )
    et, ec = estimate(Et), estimate(Ec)
    @test abs(ec.mean - et.mean) < 4 * hypot(ec.error, et.error)
    @test ec.error < 0.25 * et.error

    # 3D bulk He-4 Aziz (ShiftedForce) across M = 8, 16, 32
    N, n_dens, β, λ = 8, 0.02198, 0.5, 6.0596
    L = (N / n_dens)^(1 / 3)
    U_az = PairPotentialInteraction(AzizPotential(); rmax = 3.5, ngrid = 48, nangle = 16, nsquare = 8, cutoff = CutoffMode.ShiftedForce)
    for (idx, M) in enumerate((8, 16, 32))
        s = System(NoPotential(), U_az; N, M, β, L, dim = 3, λ, seed = 310 + idx)
        Et, Ec = sample!(
            s, canonical_moves(s), (ThermodynamicEnergy(s), CentroidVirialEnergy(s));
            thermalisation = 20_000, steps = 80_000, every = 4,
        )
        et, ec = estimate(Et), estimate(Ec)
        @test abs(ec.mean - et.mean) < 4 * hypot(ec.error, et.error)
    end
end
