# Generic contract of the two extension points, checked for every concrete potential and
# interaction the package exports. A new package type fails the coverage testset until it
# gets an instance here.
using PathIntegralMonteCarlo, Test
using PathIntegralMonteCarlo: potential, virial, periods, potential_and_gradient!, hessian!, pair_action, pair_action_derivative, pair_virial, pair_gradient,
    pair_action_virial, pair_action_gradients, interaction_range, has_virial, has_pair_action_virial, has_pair_action_gradients, prepare_interaction, is_exact_propagator
include(joinpath(@__DIR__, "..", "..", "workloads", "workloads.jl"))

potentials = [
    NoPotential(), HarmonicTrap(1.3),
    (OpticalLattice(2.0, lattice; scale = 0.5) for lattice in (lattice_angles(1), lattice_angles(25), lattice_angles(65)))...,
    OpticalLattice(2.0, [2π * k / 3 for k in 0:2]; scale = 0.5),   # no beam at -k: the full sum
    StandingWaves([2.5 => [π, 0], 2.5 => [0, π], 2.5 => π * 12 / 17 .* [1, 1], 2.5 => π * 12 / 17 .* [1, -1]]),
]
# Interactions as specified (`INTERACTIONS` of the shared workloads), and as a system with
# τ = 0.1, λ = 0.5 evaluates them in each of their dimensions.
specified = first.(INTERACTIONS)
interactions = [(prepare_interaction(U, dim, 0.1, 0.5, 8.0), dim) for (U, dim) in INTERACTIONS]

# Every non-abstract public type below T, parametric ones included, by type name.
function package_types(T)
    found = Set{Core.TypeName}()
    for n in names(PathIntegralMonteCarlo)
        x = getfield(PathIntegralMonteCarlo, n)
        x isa Type || continue
        u = Base.unwrap_unionall(x)
        u isa DataType && !isabstracttype(u) && u <: T && push!(found, u.name)
    end
    return found
end
covered(instances) = Set(Base.unwrap_unionall(typeof(x)).name for x in instances)

@testset "Every package potential and interaction is covered" begin
    @test !isempty(package_types(PathIntegralMonteCarlo.AbstractPotential))
    @test package_types(PathIntegralMonteCarlo.AbstractPotential) == covered(potentials)
    @test package_types(PathIntegralMonteCarlo.AbstractInteraction) == covered(specified) ∪ covered(first.(interactions))
end

@testset "Potential contract: $(nameof(typeof(V)))" for V in potentials
    h = 1.0e-6
    for x in ([0.3, -0.2], [1.1, 0.4], [-0.7, 2.3])
        @test potential(V, x) isa Float64
        fd = sum(x[i] * (potential(V, x .+ h .* (1:2 .== i)) - potential(V, x .- h .* (1:2 .== i))) / 2h for i in 1:2)
        @test virial(V, x) ≈ fd atol = 1.0e-6 rtol = 1.0e-6
        @test PathIntegralMonteCarlo.has_gradient(V) && PathIntegralMonteCarlo.has_hessian(V)
        g = fill(NaN, 2)
        @test potential_and_gradient!(g, V, x) === potential(V, x)
        central = [(potential(V, x .+ h .* (1:2 .== i)) - potential(V, x .- h .* (1:2 .== i))) / 2h for i in 1:2]
        @test g ≈ central atol = 1.0e-6 rtol = 1.0e-6
        @test sum(x .* g) ≈ virial(V, x) atol = 1.0e-12 rtol = 1.0e-12
        # the Hessian against a central difference of the gradient, column by column
        H = fill(NaN, 2, 2)
        @test hessian!(H, V, x) === H
        gradient_at(y) = (gy = zeros(2); potential_and_gradient!(gy, V, y); gy)
        for b in 1:2
            column = (gradient_at(x .+ h .* (1:2 .== b)) .- gradient_at(x .- h .* (1:2 .== b))) ./ 2h
            @test H[:, b] ≈ column atol = 1.0e-5 rtol = 1.0e-6
        end
        @test H == H'
    end
    # declared periods are periods: none, or one per axis
    p = periods(V)
    @test p isa Vector{Float64} && (isempty(p) || length(p) == 2)
    for d in eachindex(p), x in ([0.3, -0.2], [1.1, 0.4])
        0 < p[d] < Inf && @test potential(V, x .+ p[d] .* (1:2 .== d)) ≈ potential(V, x) atol = 1.0e-10
    end
end

@testset "Interaction contract: $(nameof(typeof(U))), dim = $dim" for (U, dim) in interactions
    τ, λ = 0.1, 0.5
    # a prepared interaction is its own prepared form for the system it was prepared for
    @test prepare_interaction(U, dim, τ, λ) === U
    R = interaction_range(U)
    @test R > 0
    if PathIntegralMonteCarlo.is_anisotropic(U)
        @test_throws ArgumentError PathIntegralMonteCarlo.bead_term(U, 0.25)
        @test_throws ArgumentError pair_action(U, 0.25, 0.36, 0.01, τ, λ)
        @test_throws ArgumentError pair_action_derivative(U, 0.25, 0.36, 0.01, τ, λ)
    else
        # a link that starts at contact has zero weight for a hard core; then a link that ends
        # there has zero weight too, even with its other end beyond the range
        core = pair_action(U, 1.0e-12, 0.25, 0.25, τ, λ) == -Inf
        core && @test pair_action(U, 0.25, 1.0e-12, 0.25, τ, λ) == -Inf
        core && isfinite(R) && @test pair_action(U, (1.01R)^2, 1.0e-12, (1.01R)^2, τ, λ) == -Inf
        # a link with either end beyond the range has exactly zero action and derivative
        if isfinite(R)
            for (rr, rr′) in (((1.01R)^2, (1.2R)^2), ((1.001R)^2, (0.5R)^2), ((0.5R)^2, (1.001R)^2))
                @test pair_action(U, rr, rr′, 0.3, τ, λ) === 0.0
                @test pair_action_derivative(U, rr, rr′, 0.3, τ, λ) === 0.0
            end
        end
        @test pair_action(U, 0.25, 0.36, 0.01, τ, λ) isa Float64
        @test pair_action_derivative(U, 0.25, 0.36, 0.01, τ, λ) isa Float64
        # an exact propagator is a function of one relative path, read as one by link_geometry,
        # and such a pair action is symmetric under reversing the path
        if is_exact_propagator(U)
            for (rr, rr′, dd) in ((0.25, 0.36, 0.01), (0.04, 0.9, 1.2), (0.01, 0.02, 0.05))
                @test pair_action(U, rr, rr′, dd, τ, λ) ≈ pair_action(U, rr′, rr, dd, τ, λ) rtol = 1.0e-13
                @test pair_action_derivative(U, rr, rr′, dd, τ, λ) ≈ pair_action_derivative(U, rr′, rr, dd, τ, λ) rtol = 1.0e-13
            end
        end
        # the derivative matches a finite difference in τ, for interactions not fixed to one τ
        h = 1.0e-6
        τ_free = try
            prepare_interaction(U, dim, τ - h, λ) === U && prepare_interaction(U, dim, τ + h, λ) === U
        catch
            false
        end
        if τ_free
            for (rr, rr′, dd) in ((0.25, 0.36, 0.01), (0.9, 0.4, 0.2))
                fd = (pair_action(U, rr, rr′, dd, τ + h, λ) - pair_action(U, rr, rr′, dd, τ - h, λ)) / 2h
                @test pair_action_derivative(U, rr, rr′, dd, τ, λ) ≈ fd atol = 1.0e-7 rtol = 1.0e-6
            end
        end
    end
    # a primitive pair potential: the link action is -τ U(r) when r = r′
    Upot(rr) = -pair_action(U, rr, rr, 0.0, τ, λ) / τ
    if has_virial(U) && !has_pair_action_virial(U)
        h = 1.0e-6
        for r in (0.3, 0.8, 1.4)
            @test pair_virial(U, r^2) ≈ Upot(r^2) + r * (Upot((r + h)^2) - Upot((r - h)^2)) / 4h atol = 1.0e-8 rtol = 1.0e-6
        end
    end
    if has_pair_action_virial(U)
        h = 1.0e-6
        for (rr, rr′, dd) in ((0.25, 0.36, 0.01), (0.64, 0.81, 0.04))
            scaled(scale) = pair_action(U, scale^2 * rr, scale^2 * rr′, scale^2 * dd, τ, λ)
            dscale = (scaled(exp(h)) - scaled(exp(-h))) / 2h
            reconstructed = -pair_action_derivative(U, rr, rr′, dd, τ, λ) - dscale / (2τ)
            @test pair_action_virial(U, rr, rr′, dd, τ, λ) ≈ reconstructed atol = 1.0e-7 rtol = 1.0e-6
        end
    end
    if has_pair_action_gradients(U)
        h = 1.0e-6
        r_base = isfinite(R) ? 0.55 * R : 0.7
        r_vec = dim == 1 ? [r_base] : dim == 2 ? [0.8 * r_base, -0.5 * r_base] : [0.7 * r_base, -0.5 * r_base, 0.35 * r_base]
        rp_vec = dim == 1 ? [1.1 * r_base] : dim == 2 ? [0.6 * r_base, 0.7 * r_base] : [0.55 * r_base, -0.3 * r_base, 0.75 * r_base]
        rr_g = sum(abs2, r_vec)
        rrp_g = sum(abs2, rp_vec)
        dd_g = sum(abs2, r_vec .- rp_vec)
        A, B, C = pair_action_gradients(U, rr_g, rrp_g, dd_g, τ, λ)
        grad_r = A .* r_vec .+ C .* rp_vec
        grad_rp = B .* rp_vec .+ C .* r_vec
        fd_r = [
            (
                pair_action(U, sum(abs2, r_vec .+ h .* (1:dim .== k)), rrp_g, sum(abs2, r_vec .+ h .* (1:dim .== k) .- rp_vec), τ, λ) -
                    pair_action(U, sum(abs2, r_vec .- h .* (1:dim .== k)), rrp_g, sum(abs2, r_vec .- h .* (1:dim .== k) .- rp_vec), τ, λ)
            ) / 2h for k in 1:dim
        ]
        fd_rp = [
            (
                pair_action(U, rr_g, sum(abs2, rp_vec .+ h .* (1:dim .== k)), sum(abs2, r_vec .- (rp_vec .+ h .* (1:dim .== k))), τ, λ) -
                    pair_action(U, rr_g, sum(abs2, rp_vec .- h .* (1:dim .== k)), sum(abs2, r_vec .- (rp_vec .- h .* (1:dim .== k))), τ, λ)
            ) / 2h for k in 1:dim
        ]
        @test grad_r ≈ fd_r atol = 1.0e-6 rtol = 1.0e-6
        @test grad_rp ≈ fd_rp atol = 1.0e-6 rtol = 1.0e-6
        # Chain-rule check of ∂_α (-u(r + (α-1)δr, r′ + (α-1)δr′))|_{α=1}
        dr_vec = [0.13 * (-1)^k for k in 1:dim]
        drp_vec = [-0.09 * k for k in 1:dim]
        u_alpha(α) = -pair_action(U, sum(abs2, r_vec .+ (α - 1) .* dr_vec), sum(abs2, rp_vec .+ (α - 1) .* drp_vec), sum(abs2, (r_vec .- rp_vec) .+ (α - 1) .* (dr_vec .- drp_vec)), τ, λ)
        fd_alpha = (u_alpha(1.0 + h) - u_alpha(1.0 - h)) / (2h)
        analytic_alpha = -(sum(grad_r .* dr_vec) + sum(grad_rp .* drp_vec))
        @test analytic_alpha ≈ fd_alpha atol = 1.0e-6 rtol = 1.0e-6
    end
    if PathIntegralMonteCarlo.has_gradient(U)
        # the gradient of the same pair potential is pair_gradient · r
        h = 1.0e-6
        for r in (0.3, 0.8, 1.4)
            @test pair_gradient(U, r^2) * r ≈ (Upot((r + h)^2) - Upot((r - h)^2)) / 2h atol = 1.0e-8 rtol = 1.0e-6
        end
    end
    if PathIntegralMonteCarlo.has_hessian(U)
        # the second radial derivative: the Hessian along the separation
        h = 1.0e-4
        for r in (0.3, 0.8, 1.4)
            @test PathIntegralMonteCarlo.pair_hessian(U, r^2) ≈ (Upot((r + h)^2) - 2Upot(r^2) + Upot((r - h)^2)) / h^2 atol = 1.0e-5 rtol = 1.0e-5
        end
    end
    if PathIntegralMonteCarlo.is_anisotropic(U) && PathIntegralMonteCarlo.has_vector_gradient(U)
        h = 1.0e-6
        for (dx, dy, dz) in ((0.7, -0.5, 0.9), (1.3, 0.4, -0.8))
            v, gx, gy, gz = PathIntegralMonteCarlo.pair_value_and_gradient_vec(U, dx, dy, dz)
            @test v ≈ PathIntegralMonteCarlo.bead_term_vec(U, dx, dy, dz) atol = 1.0e-12 rtol = 1.0e-12
            @test gx ≈ (PathIntegralMonteCarlo.bead_term_vec(U, dx + h, dy, dz) - PathIntegralMonteCarlo.bead_term_vec(U, dx - h, dy, dz)) / 2h atol = 1.0e-6 rtol = 1.0e-6
            @test gy ≈ (PathIntegralMonteCarlo.bead_term_vec(U, dx, dy + h, dz) - PathIntegralMonteCarlo.bead_term_vec(U, dx, dy - h, dz)) / 2h atol = 1.0e-6 rtol = 1.0e-6
            @test gz ≈ (PathIntegralMonteCarlo.bead_term_vec(U, dx, dy, dz + h) - PathIntegralMonteCarlo.bead_term_vec(U, dx, dy, dz - h)) / 2h atol = 1.0e-6 rtol = 1.0e-6
        end
    end
end
