using PIMC, Test
using PIMC: pair_action, pair_action_derivative, hardcore_radius, prepare_interaction

@testset "Harmonic pair action" begin
    U = HarmonicPair(2.0)
    # primitive pair action -τ/2 (U(r) + U(r′)), U = κ r²/2, arguments are squared lengths
    @test pair_action(U, 1.0, 4.0, 1.0, 0.1, 0.5) ≈ -0.1 / 2 * (1.0 + 4.0)
    @test pair_action_derivative(U, 1.0, 4.0, 1.0, 0.1, 0.5) ≈ -(1.0 + 4.0) / 2
    @test hardcore_radius(U) == 0.0
end

@testset "2D contact interaction (pair-product)" begin
    g0, λ, τ = 1.6, 0.5, 0.1
    spec = ContactInteraction2D(g0; rmax = 4.0, ngrid = 24)
    U = prepare_interaction(spec, 2, τ, λ)
    a = hardcore_radius(U)
    @test a ≈ exp(-2π / g0)
    @test pair_action(U, (a / 2)^2, 1.0, 1.0, τ, λ) == -Inf
    # far apart the pair propagator reduces to the free one
    @test abs(pair_action(U, 3.5^2, 3.6^2, 0.01, τ, λ)) < 1.0e-3
    # repulsive: two particles at the same separation are suppressed near contact
    @test pair_action(U, 0.2^2, 0.2^2, 0.0, τ, λ) < pair_action(U, 1.0^2, 1.0^2, 0.0, τ, λ)
    # τ-derivative used by the energy estimator agrees with a finite difference across tables
    ϵ = 1.0e-4
    Up, Um = prepare_interaction(spec, 2, τ + ϵ, λ), prepare_interaction(spec, 2, τ - ϵ, λ)
    args = (0.6^2, 0.7^2, 0.15^2)
    fd = (pair_action(Up, args..., τ + ϵ, λ) - pair_action(Um, args..., τ - ϵ, λ)) / 2ϵ
    @test pair_action_derivative(U, args..., τ, λ) ≈ fd rtol = 1.0e-3
end

@testset "A contact interaction is tabulated for the system's time step" begin
    spec = ContactInteraction2D(1.6; rmax = 2.0, ngrid = 8)
    s = System(NoPotential(), spec; N = 2, M = 10, β = 1.0, L = 2.0, λ = 0.5, seed = 1)
    @test s isa System{NoPotential, PIMC.ContactPropagator2D}
    # a shared table must match the system it is used in
    U = prepare_interaction(spec, 2, 0.1, 0.5)
    @test System(NoPotential(), U; N = 2, M = 10, β = 1.0, L = 2.0, λ = 0.5, seed = 1) isa System
    @test_throws ArgumentError System(NoPotential(), U; N = 2, M = 20, β = 1.0, L = 2.0, λ = 0.5)
end
