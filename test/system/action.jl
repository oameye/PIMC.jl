# The action of a system: construction, what each action accepts, and the positions at which
# the observables of the Takahashi-Imada action read the beads.
using PIMC, Test
using PIMC: observe!, check_invariants

trap(; N = 2, action = Primitive(), kwargs...) =
    System(HarmonicTrap(1.0); N, M = 8, β = 2.0, L = 12.0, seed = 1, initial_extent = 2.0, action, kwargs...)

@testset "The action is chosen at construction" begin
    @test trap() isa System{HarmonicTrap, NoInteraction, Primitive}
    @test trap(action = TakahashiImada()) isa System{HarmonicTrap, NoInteraction, TakahashiImada}
    # an exact pair propagator is accepted, a primitive pair potential is not
    U = ContactInteraction(1.0; rmax = 1.5, ngrid = 16)
    c = System(HarmonicTrap(1.0), U; N = 2, M = 8, β = 2.0, L = 12.0, seed = 1, initial_extent = 2.0, action = TakahashiImada())
    @test check_invariants(c)
    @test PIMC.is_exact_propagator(U) && PIMC.is_exact_propagator(NoInteraction())
    @test !PIMC.is_exact_propagator(HarmonicInteraction(1.0))
    @test_throws ArgumentError System(HarmonicTrap(1.0), HarmonicInteraction(1.0); N = 2, M = 8, β = 2.0, L = 12.0, action = TakahashiImada())
end

# A pair potential in the primitive approximation that a user writes through the interaction
# interface, without declaring anything about the action.
struct UserPair <: PIMC.AbstractInteraction
    κ::Float64
end
PIMC.pair_action(U::UserPair, rr, rr′, dd, τ, λ) = -τ / 2 * (U.κ / 2) * (rr + rr′)
PIMC.pair_action_derivative(U::UserPair, rr, rr′, dd, τ, λ) = -(U.κ / 2) * (rr + rr′) / 2
PIMC.hard_core_radius(::UserPair) = 0.0

@testset "A user interaction is refused unless it declares an exact pair propagator" begin
    build(action) = System(HarmonicTrap(1.0), UserPair(1.0); N = 2, M = 8, β = 2.0, L = 12.0, seed = 1, initial_extent = 2.0, action)
    @test build(Primitive()) isa System
    @test_throws ArgumentError build(TakahashiImada())
end

# A confining user potential with the value and the virial only, then with the gradient.
struct Bowl <: PIMC.AbstractPotential end
PIMC.potential(::Bowl, x::AbstractVector{Float64}) = sum(abs2, x) / 2
PIMC.virial(::Bowl, x::AbstractVector{Float64}) = sum(abs2, x)
PIMC.is_confining(::Bowl) = true
PIMC.cloud_size(::Bowl, λ::Float64, β::Float64) = PIMC.cloud_size(HarmonicTrap(1.0), λ, β)
struct GradientBowl <: PIMC.AbstractPotential end
PIMC.potential(::GradientBowl, x::AbstractVector{Float64}) = sum(abs2, x) / 2
PIMC.virial(::GradientBowl, x::AbstractVector{Float64}) = sum(abs2, x)
PIMC.is_confining(::GradientBowl) = true
PIMC.cloud_size(::GradientBowl, λ::Float64, β::Float64) = PIMC.cloud_size(HarmonicTrap(1.0), λ, β)
PIMC.has_gradient(::GradientBowl) = true
PIMC.potential_and_gradient!(g::AbstractVector{Float64}, ::GradientBowl, x::AbstractVector{Float64}) = (g .= x; sum(abs2, x) / 2)

@testset "A potential without the derivatives the action needs is refused at construction" begin
    build(V, action) = System(V; N = 1, M = 8, β = 2.0, L = 12.0, seed = 1, initial_extent = 2.0, action)
    @test VirialEnergy(build(Bowl(), Primitive())) isa VirialEnergy
    @test_throws ArgumentError build(Bowl(), TakahashiImada())
    s = build(GradientBowl(), TakahashiImada())
    @test ThermodynamicEnergy(s) isa ThermodynamicEnergy
    @test_throws ArgumentError VirialEnergy(s)
end

@testset "Without a potential the two actions sample the same chain" begin
    chains = map((Primitive(), TakahashiImada())) do action
        s = System(NoPotential(); N = 3, M = 8, β = 1.0, L = 4.0, seed = 5, action)
        E = ThermodynamicEnergy(s)
        measure!(s, canonical_moves(s), (E,); steps = 2_000)
        copy(positions(s)), estimate(E).mean
    end
    @test chains[1] == chains[2]
end

@testset "Every move keeps the cache of the effective potential" begin
    s = trap(N = 3, action = TakahashiImada())
    for moves in (canonical_moves(s), worm_moves(s))
        thermalise!(s, moves; steps = 5_000)
        @test check_invariants(s)
    end
end

@testset "VirialEnergy reads the Hessian term under Takahashi-Imada" begin
    # in the trap with λ = 1/2, k = 1: V + (τ²/8)|x|² + |x|²/2 + (τ²/24)|x|² per bead, so the
    # estimator is (1 + τ²/6)|x|² averaged over the beads
    τ = 0.25
    s = trap(action = TakahashiImada())
    Ev = VirialEnergy(s)
    observe!(Ev, s)
    observe!(Ev, s)
    @test estimate(Ev).mean ≈ (1 + τ^2 / 6) * sum(abs2, positions(s)) / 8
    p = trap()
    E0 = VirialEnergy(p)
    observe!(E0, p)
    observe!(E0, p)
    @test estimate(E0).mean ≈ sum(abs2, positions(p)) / 8
end

@testset "Position observables read the shifted beads" begin
    # in the trap with λ = 1/2 the shifted bead is x (1 + τ²/12)
    τ = 0.25
    a = 1 + τ^2 / 12
    s = trap(action = TakahashiImada())
    x = copy(positions(s))
    g = PairDistance(s; nbins = 4)
    observe!(g, s)
    observe!(g, s)
    @test estimate(g).mean ≈ a^2 * sum(abs2, x[:, :, 1] .- x[:, :, 2]) / 8
    nbins = 6
    d = Density(s; nbins)
    observe!(d, s)
    observe!(d, s)          # two identical samples, as `distribution` needs two
    _, n = distribution(d)
    counts = zeros(nbins, nbins)
    for p in 1:2, j in 1:8
        i = floor.(Int, (a .* x[:, j, p] .+ 6.0) ./ (12.0 / nbins)) .+ 1
        counts[i[1], i[2]] += 1
    end
    @test reshape(n, nbins, nbins) ≈ counts ./ (8 * (12.0 / nbins)^2)
    # the primitive action reads the beads themselves
    g0 = PairDistance(trap(); nbins = 4)
    observe!(g0, trap())
    observe!(g0, trap())
    @test estimate(g0).mean ≈ sum(abs2, x[:, :, 1] .- x[:, :, 2]) / 8
end
