# The action of a system: construction, what each action accepts, and the positions at which
# the observables of the Takahashi-Imada action read the beads.
using PathIntegralMonteCarlo, Test
using PathIntegralMonteCarlo: observe!, check_invariants

trap(; N = 2, action = Primitive(), kwargs...) =
    System(HarmonicTrap(1.0); N, M = 8, β = 2.0, L = 12.0, seed = 1, initial_extent = 2.0, action, kwargs...)

@testset "The action is chosen at construction" begin
    @test trap() isa System{HarmonicTrap, NoInteraction, Primitive}
    @test trap(action = TakahashiImada()) isa System{HarmonicTrap, NoInteraction, TakahashiImada}
    # an exact pair propagator is accepted, and a pair potential that gives its gradient
    U = ContactInteraction(1.0; rmax = 1.5, ngrid = 16)
    c = System(HarmonicTrap(1.0), U; N = 2, M = 8, β = 2.0, L = 12.0, seed = 1, initial_extent = 2.0, action = TakahashiImada())
    @test check_invariants(c)
    @test PathIntegralMonteCarlo.is_exact_propagator(PathIntegralMonteCarlo.prepare_interaction(U, 2, 0.25, 0.5)) && PathIntegralMonteCarlo.is_exact_propagator(NoInteraction())
    @test !PathIntegralMonteCarlo.is_exact_propagator(HarmonicInteraction(1.0))
    @test PathIntegralMonteCarlo.has_gradient(HarmonicInteraction(1.0)) && !PathIntegralMonteCarlo.has_gradient(U)
    h = System(HarmonicTrap(1.0), HarmonicInteraction(1.0); N = 2, M = 8, β = 2.0, L = 12.0, seed = 1, action = TakahashiImada())
    @test h isa System{HarmonicTrap, HarmonicInteraction, TakahashiImada}
    @test ThermodynamicEnergy(h) isa ThermodynamicEnergy
    # the virial estimator needs the Hessian of the pair potential as well as that of the trap
    @test PathIntegralMonteCarlo.has_hessian(HarmonicInteraction(1.0)) && !PathIntegralMonteCarlo.has_hessian(U)
    @test VirialEnergy(h) isa VirialEnergy
end

# A pair potential in the primitive approximation that a user writes through the interaction
# interface, without declaring anything about the action.
struct UserPair <: PathIntegralMonteCarlo.AbstractInteraction
    κ::Float64
end
PathIntegralMonteCarlo.pair_action(U::UserPair, rr, rr′, dd, τ, λ) = -τ / 2 * (U.κ / 2) * (rr + rr′)
PathIntegralMonteCarlo.pair_action_derivative(U::UserPair, rr, rr′, dd, τ, λ) = -(U.κ / 2) * (rr + rr′) / 2

# The same pair potential with its gradient, U′(r)/r = κ.
struct UserPairGradient <: PathIntegralMonteCarlo.AbstractInteraction
    κ::Float64
end
PathIntegralMonteCarlo.pair_action(U::UserPairGradient, rr, rr′, dd, τ, λ) = -τ / 2 * (U.κ / 2) * (rr + rr′)
PathIntegralMonteCarlo.pair_action_derivative(U::UserPairGradient, rr, rr′, dd, τ, λ) = -(U.κ / 2) * (rr + rr′) / 2
PathIntegralMonteCarlo.has_gradient(::UserPairGradient) = true
PathIntegralMonteCarlo.pair_gradient(U::UserPairGradient, rr) = U.κ

@testset "A user interaction is refused unless it declares an exact pair propagator or its gradient" begin
    build(U, action; seed = 1) = System(HarmonicTrap(1.0), U; N = 3, M = 8, β = 2.0, L = 12.0, seed, initial_extent = 2.0, action)
    @test build(UserPair(1.0), Primitive()) isa System
    @test_throws ArgumentError build(UserPair(1.0), TakahashiImada())
    # with the gradient it samples the chain of the shipped pair potential, bit for bit
    chains = map((UserPairGradient(1.0), HarmonicInteraction(1.0))) do U
        s = build(U, TakahashiImada(); seed = 7)
        E = ThermodynamicEnergy(s)
        measure!(s, canonical_moves(s), (E,); steps = 2_000)
        copy(positions(s)), estimate(E).mean
    end
    @test chains[1] == chains[2]
    # the virial estimator needs the Hessian of a user pair potential as well
    @test_throws ArgumentError VirialEnergy(build(UserPairGradient(1.0), TakahashiImada()))
end

# An anisotropic pair potential κ (dx² + 2dy² + 3dz²)/2 with the bead terms the interface asks
# for, declaring a gradient. The total force of the higher-order actions is taken from
# `pair_gradient(U, rr)`, a function of the distance alone, which this interaction does not have.
struct UserAnisotropicPair <: PathIntegralMonteCarlo.AbstractInteraction
    κ::Float64
end
PathIntegralMonteCarlo.is_anisotropic(::UserAnisotropicPair) = true
PathIntegralMonteCarlo.has_bead_terms(::UserAnisotropicPair) = true
PathIntegralMonteCarlo.has_gradient(::UserAnisotropicPair) = true
PathIntegralMonteCarlo.bead_term_vec(U::UserAnisotropicPair, dx::Float64, dy::Float64, dz::Float64) = U.κ * (dx^2 + 2dy^2 + 3dz^2) / 2
PathIntegralMonteCarlo.bead_pair_action(::UserAnisotropicPair, g, g′, τ) = -τ / 2 * (g + g′)
PathIntegralMonteCarlo.bead_pair_action_derivative(::UserAnisotropicPair, g, g′, τ) = -(g + g′) / 2

@testset "An anisotropic interaction is refused by the actions with pair forces" begin
    build(action) = System(HarmonicTrap(1.0), UserAnisotropicPair(1.0); N = 2, M = 8, β = 2.0, L = 12.0, dim = 3, seed = 1, initial_extent = 2.0, action)
    s = build(Primitive())
    measure!(s, canonical_moves(s), (); steps = 200)
    @test check_invariants(s)
    @test_throws "anisotropic interaction does not define" build(TakahashiImada())
    @test_throws "anisotropic interaction does not define" build(Chin())
end

# A confining user potential with the value and the virial only, then with the gradient.
struct Bowl <: PathIntegralMonteCarlo.AbstractPotential end
PathIntegralMonteCarlo.potential(::Bowl, x::AbstractVector{Float64}) = sum(abs2, x) / 2
PathIntegralMonteCarlo.virial(::Bowl, x::AbstractVector{Float64}) = sum(abs2, x)
PathIntegralMonteCarlo.is_confining(::Bowl) = true
PathIntegralMonteCarlo.cloud_size(::Bowl, λ::Float64, β::Float64) = PathIntegralMonteCarlo.cloud_size(HarmonicTrap(1.0), λ, β)
struct GradientBowl <: PathIntegralMonteCarlo.AbstractPotential end
PathIntegralMonteCarlo.potential(::GradientBowl, x::AbstractVector{Float64}) = sum(abs2, x) / 2
PathIntegralMonteCarlo.virial(::GradientBowl, x::AbstractVector{Float64}) = sum(abs2, x)
PathIntegralMonteCarlo.is_confining(::GradientBowl) = true
PathIntegralMonteCarlo.cloud_size(::GradientBowl, λ::Float64, β::Float64) = PathIntegralMonteCarlo.cloud_size(HarmonicTrap(1.0), λ, β)
PathIntegralMonteCarlo.has_gradient(::GradientBowl) = true
PathIntegralMonteCarlo.potential_and_gradient!(g::AbstractVector{Float64}, ::GradientBowl, x::AbstractVector{Float64}) = (g .= x; sum(abs2, x) / 2)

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

@testset "The force term of a pair potential, from the positions" begin
    # trap k = 1 and pair κ, λ = 1/2: F_p = x_p + κ Σ_q (x_p - x_q). The energy estimator
    # holds (τ²/8) Σ|F|² per slice beside V and the pair potential, and a position
    # observable reads x_p + (τ²/12) F_p.
    κ, τ, N, M = 0.7, 0.25, 3, 8
    build(action) = System(HarmonicTrap(1.0), HarmonicInteraction(κ); N, M, β = 2.0, L = 40.0, seed = 9, initial_extent = 2.0, action)
    s, p = build(TakahashiImada()), build(Primitive())
    x = copy(positions(s))
    @test x == positions(p)   # the start draws no weight
    F = [x[:, j, a] + κ * sum(x[:, j, a] - x[:, j, b] for b in 1:N) for j in 1:M, a in 1:N]
    energy(system) = (E = ThermodynamicEnergy(system); observe!(E, system); observe!(E, system); estimate(E).mean)
    @test energy(s) - energy(p) ≈ τ^2 / 8 * sum(f -> sum(abs2, f), F) / M
    g = PairDistance(s; nbins = 4)
    observe!(g, s)
    observe!(g, s)
    shifted(j, a) = x[:, j, a] + τ^2 / 12 * F[j, a]
    @test estimate(g).mean ≈ sum(sum(abs2, shifted(j, a) - shifted(j, b)) for j in 1:M, a in 1:N for b in (a + 1):N) / (M * N * (N - 1) / 2)
    @test check_invariants(s)
end

@testset "The virial energy adds the scaling derivative of the squared forces, from the positions" begin
    # trap k = 1 and pair κ, λ = 1/2: H_V = 1 and U″ = κ, so per slice the estimator holds
    # (τ²/24) (3 Σ_p |F_p|² + Σ_p x_p·F_p + κ Σ_{p<q} (x_p - x_q)·(F_p - F_q)) beside the primitive one
    κ, τ, N, M = 0.7, 0.25, 3, 8
    build(action) = System(HarmonicTrap(1.0), HarmonicInteraction(κ); N, M, β = 2.0, L = 40.0, seed = 9, initial_extent = 2.0, action)
    s, p = build(TakahashiImada()), build(Primitive())
    x = copy(positions(s))
    F = [x[:, j, a] + κ * sum(x[:, j, a] - x[:, j, b] for b in 1:N) for j in 1:M, a in 1:N]
    energy(system) = (E = VirialEnergy(system); observe!(E, system); observe!(E, system); estimate(E).mean)
    Q(j) = sum(x[:, j, a]' * F[j, a] for a in 1:N) + κ * sum((x[:, j, a] - x[:, j, b])' * (F[j, a] - F[j, b]) for a in 1:N for b in (a + 1):N)
    Φ(j) = sum(f -> sum(abs2, f), F[j, :])
    @test energy(s) - energy(p) ≈ τ^2 / 24 * sum(3Φ(j) + Q(j) for j in 1:M) / M
end

@testset "The force of a pair is taken at the minimum image" begin
    # a box narrower than the cloud: some pairs are closer through the boundary, and the
    # force between them points that way
    κ, N, M, L = 0.7, 3, 8, 3.0
    build(action) = System(HarmonicTrap(1.0), HarmonicInteraction(κ); N, M, β = 2.0, L, seed = 9, initial_extent = 1.5, action)
    s, p = build(TakahashiImada()), build(Primitive())
    τ = 2.0 / M
    x = copy(positions(s))
    image(d) = d .- L .* round.(d ./ L)
    @test any(any(abs.(x[:, j, a] - x[:, j, b]) .> L / 2) for j in 1:M, a in 1:N, b in 1:N)
    F = [x[:, j, a] + κ * sum(image(x[:, j, a] - x[:, j, b]) for b in 1:N) for j in 1:M, a in 1:N]
    energy(system) = (E = ThermodynamicEnergy(system); observe!(E, system); observe!(E, system); estimate(E).mean)
    @test energy(s) - energy(p) ≈ τ^2 / 8 * sum(f -> sum(abs2, f), F) / M
    direct = [x[:, j, a] + κ * sum(x[:, j, a] - x[:, j, b] for b in 1:N) for j in 1:M, a in 1:N]
    @test !(energy(s) - energy(p) ≈ τ^2 / 8 * sum(f -> sum(abs2, f), direct) / M)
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
