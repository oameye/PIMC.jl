# The force term of the virial energy under Takahashi-Imada with a pair potential, for a pair
# potential that is not quadratic. With U = κ r²/2 the pair Hessian equals the pair gradient and
# the term equals that of the squared force by Euler's theorem, so a test with the harmonic pair
# cannot tell pair_hessian from pair_gradient. Here U = a r⁴/4, with U′/r = a r² and U″ = 3 a r²,
# and the expected term is built from the squared total force alone: its scaling derivative
# is taken by finite differences, and does not use the algebra of docs/derivations.md §17.
using PathIntegralMonteCarlo, Test
using PathIntegralMonteCarlo: observe!

struct Quartic <: PathIntegralMonteCarlo.AbstractInteraction
    a::Float64
end
quartic(rr, a) = a * rr^2 / 4
PathIntegralMonteCarlo.pair_action(U::Quartic, rr, rr′, dd, τ, λ) = -τ / 2 * (quartic(rr, U.a) + quartic(rr′, U.a))
PathIntegralMonteCarlo.pair_action_derivative(U::Quartic, rr, rr′, dd, τ, λ) = -(quartic(rr, U.a) + quartic(rr′, U.a)) / 2
PathIntegralMonteCarlo.has_gradient(::Quartic) = true
PathIntegralMonteCarlo.pair_gradient(U::Quartic, rr) = U.a * rr
PathIntegralMonteCarlo.has_hessian(::Quartic) = true
PathIntegralMonteCarlo.pair_hessian(U::Quartic, rr) = 3U.a * rr
PathIntegralMonteCarlo.has_virial(::Quartic) = true
PathIntegralMonteCarlo.pair_virial(U::Quartic, rr) = 3U.a * rr^2 / 4   # U + r U′/2

@testset "Virial energy, force term with a quartic pair potential, dim = $dim" for dim in 1:3
    a, N, M, β, λ = 0.6, 3, 6, 2.0, 0.5
    τ = β / M
    build(action) = System(HarmonicTrap(1.0), Quartic(a); N, M, β, L = 60.0, dim, seed = 3, initial_extent = 2.0, action)
    s, p = build(TakahashiImada()), build(Primitive())
    x = copy(positions(s))
    @test x == positions(p)   # the start draws no weight
    # F_i = x_i + Σ_k a |x_i - x_k|² (x_i - x_k), the trap and the pair force
    force(xj) = [xj[:, i] + sum(a * sum(abs2, xj[:, i] - xj[:, k]) * (xj[:, i] - xj[:, k]) for k in 1:N if k != i) for i in 1:N]
    Φ(xj) = sum(f -> sum(abs2, f), force(xj))
    h = 1.0e-5
    scaling(xj) = (Φ((1 + h) * xj) - Φ((1 - h) * xj)) / 2h   # Σ x·∇Φ
    expected = τ^2 * λ / 12 * sum(3Φ(x[:, j, :]) + scaling(x[:, j, :]) / 2 for j in 1:M) / M
    energy(system) = (E = VirialEnergy(system); observe!(E, system); observe!(E, system); estimate(E).mean)
    @test energy(s) - energy(p) ≈ expected rtol = 1.0e-7
    # the Hessian is what makes it differ from the squared force alone
    @test abs(expected - τ^2 * λ / 12 * sum(4Φ(x[:, j, :]) for j in 1:M) / M) > 1.0e-3 * abs(expected)
end
