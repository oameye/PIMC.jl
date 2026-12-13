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

@testset "Ideal-boson recursion reproduces the one- and two-particle references" begin
    β, M, d = 1.0, 10, 2
    E1, f1 = trapped_bosons(β, M, d, 1)
    @test E1 ≈ exact_energy_1(β, M, d)
    @test f1 == [1.0]
    E2, f2 = trapped_bosons(β, M, d, 2)
    @test E2 ≈ exact_energy_2bosons(β, M, d)
    @test f2[2] ≈ exchange_probability(β, M, d)
    E4, f4 = trapped_bosons(2.0, 12, 2, 4)
    @test sum(f4) ≈ 1
    # continuum limit of four bosons in the 2D trap from Z₄ with z(kβ) = (2 sinh(kβ/2))⁻²
    function lnZ4(β)
        z(k) = (2sinh(k * β / 2))^-2
        Z = [1.0]
        for n in 1:4
            push!(Z, sum(z(k) * Z[n - k + 1] for k in 1:n) / n)
        end
        return log(Z[5])
    end
    h = 1.0e-5
    @test first(trapped_bosons(2.0, 4000, 2, 4)) ≈ -(lnZ4(2 + h) - lnZ4(2 - h)) / 2h rtol = 1.0e-6
end

@testset "Three interacting bosons reduce to the ideal-boson recursion at κ = 0" begin
    for (β, M) in ((1.0, 10), (2.0, 3))
        E, _, exchanged, fractions = pair_bosons(β, M, 2, 3; κ = 0.0)
        E3, f3 = trapped_bosons(β, M, 2, 3)
        @test E ≈ E3
        @test exchanged ≈ 1 - f3[1]
        @test fractions ≈ f3
    end
end

@testset "Free bosons on the torus reach the classical and the ground-state limits" begin
    L, λ, d, N = 4.0, 0.5, 2, 4
    E, f = free_bosons(1.0e-3, L, λ, d, N)
    @test E ≈ d * N / (2 * 1.0e-3) rtol = 1.0e-2          # equipartition at high temperature
    @test f[1] ≈ 1 atol = 1.0e-2                           # and no exchange
    E, f = free_bosons(200.0, L, λ, d, N)
    @test abs(E) < 1.0e-6                                  # all particles in the k = 0 state
    @test f ≈ fill(1 / N, N) atol = 1.0e-6                 # every cycle length equally likely
end

@testset "The rotating-trap reference is the curvature of ln Z_M(ω)" begin
    # Independent form: the plane weight of a cycle of n = kM beads as the product over its
    # complex modes with the closing link turned by -ikβω, and Z_N(ω) from the recursion.
    function lnZ(β, M, d, N, ω)
        τ = β / M
        function z(k)
            n = k * M
            plane = real(prod(1 / (2 + τ^2 - 2cos((2π * j - im * k * β * ω) / n)) for j in 0:(n - 1)))
            return plane * (d == 3 ? exp(mode_lnz(periodic(n), τ, 1.0)) : 1.0)
        end
        Z = [1.0]
        for n in 1:N
            push!(Z, sum(z(k) * Z[n - k + 1] for k in 1:n) / n)
        end
        return log(Z[N + 1])
    end
    h = 1.0e-3
    for (β, M, d, N) in ((1.0, 10, 2, 1), (2.0, 16, 2, 3), (2.0, 16, 3, 3))
        _, I, I_cl = trapped_bosons_rotation(β, M, d, N)
        curvature = (lnZ(β, M, d, N, h) - 2lnZ(β, M, d, N, 0.0) + lnZ(β, M, d, N, -h)) / h^2
        @test I ≈ curvature / β rtol = 1.0e-5
    end
    # one particle, continuum: I/I_cl = 2βn(n + 1)/(2n + 1) with n the Bose factor of the trap
    n = 1 / (exp(1.0) - 1)
    @test first(trapped_bosons_rotation(1.0, 4000, 2, 1)) ≈ 1 - 2n * (n + 1) / (2n + 1) rtol = 1.0e-5
    @test last(trapped_bosons_rotation(1.0, 10, 2, 1)) ≈ 2 * mode_x2(periodic(10), 0.1, 1.0, 10, 1.0)   # I_cl = m⟨x² + y²⟩
end
