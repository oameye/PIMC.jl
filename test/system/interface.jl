# Generic contract of the two extension points, checked for every concrete potential and
# interaction the package exports. A new package type fails the coverage testset until it
# gets an instance here.
using PIMC, Test
using PIMC: potential, virial, pair_action, pair_action_derivative, pair_virial, hardcore_radius,
    interaction_range, supports_virial

potentials = [FreeSpace(), HarmonicTrap(1.3), OpticalLattice(2.0, IntegerLattice.Square; scale = 0.5)]
interactions = [NoInteraction(), HarmonicPair(0.7), ContactInteraction2D(2.0; τ = 0.1, λ = 0.5, rmax = 1.5, ngrid = 32)]

package_types(T) = [getfield(PIMC, n) for n in names(PIMC) if (x = getfield(PIMC, n)) isa DataType && isconcretetype(x) && x <: T]

@testset "Every package potential and interaction is covered" begin
    @test Set(package_types(AbstractPotential)) == Set(typeof.(potentials))
    @test Set(package_types(AbstractInteraction)) == Set(typeof.(interactions))
end

@testset "Potential contract: $(nameof(typeof(V)))" for V in potentials
    h = 1.0e-6
    for x in ([0.3, -0.2], [1.1, 0.4], [-0.7, 2.3])
        @test potential(V, x) isa Float64
        fd = sum(x[i] * (potential(V, x .+ h .* (1:2 .== i)) - potential(V, x .- h .* (1:2 .== i))) / 2h for i in 1:2)
        @test virial(V, x) ≈ fd atol = 1.0e-6 rtol = 1.0e-6
    end
end

@testset "Interaction contract: $(nameof(typeof(U)))" for U in interactions
    τ, λ = 0.1, 0.5
    a, R = hardcore_radius(U), interaction_range(U)
    @test a >= 0 && R > a
    # a link inside the hard core has zero weight
    a > 0 && @test pair_action(U, (a / 2)^2, 0.25, 0.1, τ, λ) == -Inf
    # beyond the range both the action and its derivative are exact zeros
    if isfinite(R)
        for (rr, rr′) in (((1.01R)^2, (1.2R)^2), ((1.01R)^2, (0.5R)^2))
            @test pair_action(U, rr, rr′, 0.3, τ, λ) === 0.0
            @test pair_action_derivative(U, rr, rr′, 0.3, τ, λ) === 0.0
        end
    end
    @test pair_action(U, 0.25, 0.36, 0.01, τ, λ) isa Float64
    @test pair_action_derivative(U, 0.25, 0.36, 0.01, τ, λ) isa Float64
    if supports_virial(U)
        # a primitive pair potential: the link action is -τ U(r) when r = r′
        Upot(rr) = -pair_action(U, rr, rr, 0.0, τ, λ) / τ
        h = 1.0e-6
        for r in (0.3, 0.8, 1.4)
            @test pair_virial(U, r^2) ≈ Upot(r^2) + r * (Upot((r + h)^2) - Upot((r - h)^2)) / 4h atol = 1.0e-8 rtol = 1.0e-6
        end
    end
end
