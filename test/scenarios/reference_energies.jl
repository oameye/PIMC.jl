# The exact references used by the scenario tests are mutually consistent and reach the
# known continuum limits.
using Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))

@testset "Finite-M references reach the continuum limit" begin
    @test exact_energy_1(1.0, 4000, 2) ≈ coth(0.5) rtol = 1.0e-7
    z(β) = 1 / (2sinh(β / 2))
    lnZ(β) = log((z(β)^4 + z(2β)^2) / 2)
    h = 1.0e-5
    @test exact_energy_2bosons(2.0, 4000, 2) ≈ -(lnZ(2 + h) - lnZ(2 - h)) / 2h rtol = 1.0e-6
end

@testset "Mode decomposition matches the ring-polymer form" begin
    # Two free bosons: Z = ½[z_M^{2d} + z_{2M}^d] with one ring of 2M beads for the exchange.
    lnz(M, τ) = -0.5 * sum(log(2 - 2cos(2π * k / M) + τ^2) for k in 0:(M - 1))
    dlnz(M, τ, M₀) = -(τ / M₀) * sum(1 / (2 - 2cos(2π * k / M) + τ^2) for k in 0:(M - 1))
    β, M, d = 1.0, 10, 2
    τ = β / M
    a, da = 2d * lnz(M, τ), 2d * dlnz(M, τ, M)
    b, db = d * lnz(2M, τ), d * dlnz(2M, τ, M)
    wa = 1 / (1 + exp(b - a))
    @test exact_energy_2(β, M, d; bosons = true) ≈ -(wa * da + (1 - wa) * db)
    @test exchange_probability(β, M, d) ≈ 1 - wa
    @test exact_energy_2(β, M, d; κ = 0.0, bosons = false) ≈ 2 * exact_energy_1(β, M, d)
end
