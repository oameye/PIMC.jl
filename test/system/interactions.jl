using PIMC, Test
using PIMC: pair_action, pair_action_derivative, prepare_interaction

@testset "Harmonic pair action" begin
    U = HarmonicInteraction(2.0)
    # primitive pair action -τ/2 (U(r) + U(r′)), U = κ r²/2, arguments are squared lengths
    @test pair_action(U, 1.0, 4.0, 1.0, 0.1, 0.5) ≈ -0.1 / 2 * (1.0 + 4.0)
    @test pair_action_derivative(U, 1.0, 4.0, 1.0, 0.1, 0.5) ≈ -(1.0 + 4.0) / 2
end

@testset "2D contact interaction (pair-product)" begin
    g0, λ, τ = 1.6, 0.5, 0.1
    spec = ContactInteraction(g0; rmax = 4.0, ngrid = 24)
    U = prepare_interaction(spec, 2, τ, λ)
    a = exp(-2π / g0)   # the scattering length, the radius of the hard core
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
    spec = ContactInteraction(1.6; rmax = 1.5, ngrid = 8)
    s = System(NoPotential(), spec; N = 2, M = 10, β = 1.0, L = 4.0, λ = 0.5, seed = 1)
    @test s isa System{NoPotential, PIMC.ContactPropagator}
    # a shared table must match the system it is used in
    U = prepare_interaction(spec, 2, 0.1, 0.5)
    @test System(NoPotential(), U; N = 2, M = 10, β = 1.0, L = 4.0, λ = 0.5, seed = 1) isa System
    @test_throws ArgumentError System(NoPotential(), U; N = 2, M = 20, β = 1.0, L = 4.0, λ = 0.5)
end

# Over the links of every pair of radii in [a, rmax] at 25 angles: the number with a positive
# pair action, and whether the τ-derivative is finite wherever the action is.
function scan_links(U, a, τ, λ; rmax = 3.0)
    positive, derivative_finite = 0, true
    for r in range(a, rmax; length = 40), r′ in range(a, rmax; length = 40), θ in range(0, π; length = 25)
        dd = r^2 + r′^2 - 2r * r′ * cos(θ)
        u = pair_action(U, r^2, r′^2, dd, τ, λ)
        positive += u > 0
        isfinite(u) && (derivative_finite &= isfinite(pair_action_derivative(U, r^2, r′^2, dd, τ, λ)))
    end
    return positive, derivative_finite
end

@testset "A repulsive contact pair action is never positive, for links of any length" begin
    # the stretched link of issue #15, which the worm can propose: radii 2.632 and 2.594
    U = prepare_interaction(ContactInteraction(1.0; rmax = 3.0, ngrid = 32), 2, 0.1, 0.5)
    r, r′ = 2.632, 2.594
    @test all(dd -> pair_action(U, r^2, r′^2, dd, 0.1, 0.5) <= 0, range((r - r′)^2, (r + r′)^2; length = 200))
    # every dd the geometry allows, (r - r′)² ≤ dd ≤ (r + r′)², over the whole table
    for g0 in (0.5, 1.0, 2.0), τ in (0.05, 0.1, 0.2)
        λ = 0.5
        U = prepare_interaction(ContactInteraction(g0; rmax = 3.0, ngrid = 48), 2, τ, λ)
        positive, derivative_finite = scan_links(U, exp(-2π / g0), τ, λ)
        @test positive == 0
        @test derivative_finite
    end
end

@testset "A contact table with too much negative weight is rejected" begin
    # g0 = 4 at σ = 2λτ = 0.05: a/√σ = 0.93, and the propagator is negative for 30 % of the
    # scattering correction; g0 = 2 at the same σ (0.3 %) is accepted
    @test_throws ArgumentError prepare_interaction(ContactInteraction(4.0; rmax = 2.5, ngrid = 40), 2, 0.05, 0.5)
    @test prepare_interaction(ContactInteraction(2.0; rmax = 2.5, ngrid = 40), 2, 0.05, 0.5) isa PIMC.ContactPropagator
    # the fraction grows as τ shrinks: g0 = 2 at σ = 0.005 (a/√σ = 0.61, 16 %) is rejected
    @test_throws ArgumentError prepare_interaction(ContactInteraction(2.0; rmax = 1.0, ngrid = 40), 2, 0.025, 1 / π^2)
    # and a System built from the specification checks it too
    @test_throws ArgumentError System(NoPotential(), ContactInteraction(4.0; rmax = 2.5, ngrid = 40); N = 2, M = 10, β = 0.5, L = 8.0, λ = 0.5)
end

@testset "The negative-weight guard does not depend on the table grid" begin
    # at σ = 0.05, a/√σ = 0.33 (κ = 0.033) is accepted and a/√σ = 0.40 (κ = 0.065) rejected,
    # whatever the extent and resolution of the table
    g0(x) = -2π / log(x * sqrt(0.05))
    for (rmax, ngrid) in ((0.6, 8), (2.5, 20), (2.5, 120))
        @test prepare_interaction(ContactInteraction(g0(0.33); rmax, ngrid), 2, 0.05, 0.5) isa PIMC.ContactPropagator
        @test_throws ArgumentError prepare_interaction(ContactInteraction(g0(0.4); rmax, ngrid), 2, 0.05, 0.5)
    end
end

@testset "A finite interaction range must fit in half the box" begin
    U = ContactInteraction(1.0; rmax = 2.0, ngrid = 8)
    @test_throws ArgumentError System(NoPotential(), U; N = 2, M = 10, β = 1.0, L = 4.0, λ = 0.5, seed = 1)
    @test System(NoPotential(), U; N = 2, M = 10, β = 1.0, L = 4.1, λ = 0.5, seed = 1) isa System
    # an interaction without a finite range, such as a harmonic pair in a trap, has no limit
    @test System(HarmonicTrap(1.0), HarmonicInteraction(1.0); N = 2, M = 10, β = 1.0, L = 1.0, seed = 1) isa System
end

@testset "A two-dimensional pair propagator needs a box of 8√σ" begin
    # at σ = 2λτ = 0.25, L = 4 is the smallest accepted, as for the one-dimensional contact
    U = ContactInteraction(3.0; rmax = 0.95, ngrid = 16)
    @test_throws ArgumentError System(NoPotential(), U; N = 2, M = 4, β = 1.0, L = 3.99, λ = 0.5, seed = 1)
    @test System(NoPotential(), U; N = 2, M = 4, β = 1.0, L = 4.0, λ = 0.5, seed = 1) isa System
end

# User interactions that forward the one-dimensional hard core: one declares only that it is
# exact, the other contradicts itself by also declaring that it is not a pair propagator.
struct ExactOnly <: PIMC.AbstractInteraction end
struct ExactNotPair <: PIMC.AbstractInteraction end
const UserHardCore = Union{ExactOnly, ExactNotPair}
const hard_core = HardRodInteraction(0)
PIMC.pair_action(::UserHardCore, rr, rr′, dd, τ, λ) = pair_action(hard_core, rr, rr′, dd, τ, λ)
PIMC.pair_action_derivative(::UserHardCore, rr, rr′, dd, τ, λ) = pair_action_derivative(hard_core, rr, rr′, dd, τ, λ)
PIMC.is_exact_propagator(::UserHardCore) = true
PIMC.is_pair_propagator(::ExactNotPair) = false

@testset "An exact propagator is read as a pair propagator" begin
    @test PIMC.is_pair_propagator(ExactOnly())
    # two particles moving apart past the antipode never meet: the same reading as the
    # package's own hard core, whose per-slice reading would cross contact
    L, o = 1.0, [0.0]
    a, a′, b, b′ = [0.1], [0.4], o, [-0.3]
    @test PIMC.link_geometry(ExactOnly(), a, a′, b, b′, zeros(1), L) == PIMC.link_geometry(hard_core, a, a′, b, b′, zeros(1), L)
    @test System(NoPotential(), ExactOnly(); N = 2, M = 8, β = 1.0, L = 6.0, dim = 1, seed = 1) isa System
    @test_throws ArgumentError System(NoPotential(), ExactNotPair(); N = 2, M = 8, β = 1.0, L = 6.0, dim = 1, seed = 1)
end

# A user interaction with a finite core that is not a pair propagator: its links are read per
# slice, the plain reading of `link_geometry`, and a link ending inside the core has zero
# weight. It forbids crossing in one dimension, since the link from √σ to -√σ ends inside the
# core, so the worldlines start ordered. Ten rods of length 0.5 do not fit on a ring of 4, so
# no start has positive weight, the ordered one included, and the constructor says so; seven
# fit.
struct UserCore <: PIMC.AbstractInteraction
    a::Float64
end
PIMC.pair_action(U::UserCore, rr, rr′, dd, τ, λ) = rr < U.a^2 || rr′ < U.a^2 ? -Inf : 0.0
PIMC.pair_action_derivative(::UserCore, rr, rr′, dd, τ, λ) = 0.0

@testset "A core read per slice: a start of zero weight throws" begin
    U = UserCore(0.5)
    @test !PIMC.is_pair_propagator(U)
    @test_throws ArgumentError System(NoPotential(), U; N = 10, M = 8, β = 1.0, L = 4.0, λ = 0.5, dim = 1, seed = 1)
    s = System(NoPotential(), U; N = 7, M = 8, β = 1.0, L = 4.0, λ = 0.5, dim = 1, seed = 1)
    @test PIMC.check_invariants(s)
    @test all(diff(sort(positions(s)[1, 1, :])) .> U.a)
end
