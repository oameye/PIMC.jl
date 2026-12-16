# The Luttinger parameter of the one-dimensional Lieb-Liniger gas (`LiebLinigerInteraction(g)`)
# on a ring in the grand-canonical ensemble, from the zero-mode distributions of N and W
# (`luttinger_parameter`, docs/derivations.md §22), against the exact Bethe-ansatz K(γ)
# (`lieb_liniger_bethe` in `test/helpers/luttinger.jl`, #229).
#
# In the units of `System` (H = -λ Σ ∂² + g Σ δ), the dimensionless Lieb-Liniger coupling is
# γ = g / (2λρ). At γ = 4, ρ = 1, λ = 0.5, L = 6, β = 5 (μ = λρ² μ_Bethe(4) ≈ 1.9653, βμ ≈ 9.8,
# ⟨N⟩ ≈ 6.04), the Bethe ansatz gives K(4) = 1.9015 (clearly distinct from the Tonks limit
# K = 1 of `luttinger_tonks.jl`). The zero-mode widths are a = π²λρβ/(K²L) ≈ 1.14 and
# b = L/(4λρβ) = 0.60, and L = 6 exceeds 12√(2λτ) = 3.79 at M = 50 (τ = 0.1).
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "calibration.jl"))
include(joinpath(@__DIR__, "..", "helpers", "replicas.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))
include(joinpath(@__DIR__, "..", "helpers", "luttinger.jl"))

@testset "Bethe-ansatz Nyström solver matches compressibility and limits" begin
    for γ in (0.5, 2.0, 4.0, 10.0)
        r = lieb_liniger_bethe(γ)
        δ = 1.0e-4 * γ
        rm = lieb_liniger_bethe(γ - δ)
        rp = lieb_liniger_bethe(γ + δ)
        ep = (rp.e - rm.e) / (2δ)
        epp = (rp.e - 2r.e + rm.e) / δ^2
        K_thermo = π / sqrt(3r.e - 2γ * ep + 0.5 * γ^2 * epp)
        @test isapprox(r.K, K_thermo; rtol = 1.0e-6)
        @test isapprox(r.μ, 3r.e - γ * ep; rtol = 1.0e-6)
    end
    # Strong-coupling (Tonks-Girardeau) limit γ → ∞: e ≈ (π²/3)/(1 + 2/γ)², K ≈ (1 + 2/γ)².
    strong = lieb_liniger_bethe(1000.0)
    @test isapprox(strong.e, (π^2 / 3) / (1 + 2 / 1000.0)^2; rtol = 1.0e-6)
    @test isapprox(strong.K, (1 + 2 / 1000.0)^2; rtol = 1.0e-6)
    # Weak-coupling (Bogoliubov) limit γ → 0: K ≈ π / √(γ - γ^(3/2)/(2π)).
    weak = lieb_liniger_bethe(0.01; n = 256)
    @test isapprox(weak.K, π / sqrt(0.01 - 0.01^1.5 / (2π)); rtol = 1.0e-5)
end

# Eight chains of 6·10⁵ steps at γ = 4, L = 6, β = 5, M = 50 (τ = 0.1).
# Time-step convergence measured on the cluster (4 seeds × 3·10⁷ steps per M):
#   M =  25 (τ = 0.20): K = 1.9489 ± 0.0064 against K_Bethe(γ_eff) = 1.9113 (+1.97 %)
#   M =  50 (τ = 0.10): K = 1.9130 ± 0.0050 against K_Bethe(γ_eff) = 1.9065 (+0.34 %, 1.3σ)
#   M = 100 (τ = 0.05): K = 1.9026 ± 0.0056 against K_Bethe(γ_eff) = 1.9049 (-0.12 %, 0.4σ)
# Additional cluster checks at weaker coupling (L = β = 6..8):
#   γ = 2.0, L = β = 6, M =  30 (τ = 0.20): K = 2.5625 ± 0.0039 vs K_Bethe = 2.5342 (+1.12 %)
#   γ = 2.0, L = β = 6, M =  60 (τ = 0.10): K = 2.5501 ± 0.0062 vs K_Bethe = 2.5300 (+0.79 %)
#   γ = 2.0, L = β = 6, M = 120 (τ = 0.05): K = 2.5360 ± 0.0052 vs K_Bethe = 2.5289 (+0.28 %, 1.4σ)
#   γ = 1.0, L = β = 8, M =  80 (τ = 0.10): K = 3.4269 ± 0.0062 vs K_Bethe = 3.4324 (-0.16 %, 0.9σ)
# At M = 50 the offset (+0.0065) is about a quarter of the ~0.025 error of the 8 chains below.
@testset "Lieb-Liniger gas on a ring: K(γ) from the zero modes, γ = 4, M = 50" begin
    γ_target, ρ, λ, L, β, M, capacity, wmax = 4.0, 1.0, 0.5, 6.0, 5.0, 50, 20, 10
    bethe = lieb_liniger_bethe(γ_target)
    g = 2λ * ρ * γ_target
    μ = λ * ρ^2 * bethe.μ
    rows = replicas(1:6) do seed
        s = System(NoPotential(), LiebLinigerInteraction(g); N = 6, M, β, L, λ, dim = 1, seed, ensemble = GrandCanonical(μ; capacity))
        n, w = ParticleNumber(s), WindingNumber(s; wmax)
        sample!(s, worm_moves(s), (n, w); thermalisation = 80_000, steps = 300_000)
        K = luttinger_parameter(n, w)
        [K.mean, K.error, estimate(n).mean]
    end
    mean, error = replica_estimates(rows)
    γ_eff = g / (2λ * (mean[3] / L))
    reference = lieb_liniger_bethe(γ_eff).K
    @info "Lieb-Liniger gas on a ring, K(γ) from the zero modes" γ_eff reference K = (mean[1], error[1]) jackknife_error = mean[2] N = (mean[3], error[3])
    @test vanishes(rows[:, 1:1], reference)
    @test 0.5 < mean[2] / (error[1] * sqrt(size(rows, 1))) < 2
    @test !vanishes(rows[:, 1:1], 1.0; nσ = 6)
end
