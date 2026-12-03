# The tabulated contact pair propagator against references computed outside the package: the
# scattering correction by an independent quadrature, and the s-wave levels of the trapped
# pair (Busch et al.) through the transfer matrix of the relative coordinate at finite τ.
using PIMC, Test
using PIMC: pair_action, prepare_interaction, hard_core_radius
using LinearAlgebra: Symmetric, eigvals
include(joinpath(@__DIR__, "..", "helpers", "contact.jl"))

# Pair propagator over the peak 1/(4πσ) of the free one: e^{-dd/4σ} times e^u from the table.
tabulated(U, r, r′, θ, τ, λ) = begin
    dd = r^2 + r′^2 - 2r * r′ * cos(θ)
    exp(-dd / (4 * 2λ * τ)) * exp(pair_action(U, r^2, r′^2, dd, τ, λ))
end

@testset "Contact pair propagator against an independent quadrature, at every link angle" begin
    # Links at several angles θ between r and r′, from parallel to antiparallel, short and
    # stretched (dd/4σ up to 8.5). The reference is max(0, e^{-dd/4σ} + 4πσ T) in the same
    # units. Away from the hard core the bilinear table is accurate to 7·10⁻⁵ at these links;
    # a link factor with the wrong width, exp(-((r + r′)² - dd)/(2σ)), is off by up to 0.2.
    λ = 0.5
    for (g0, τ) in ((1.0, 0.1), (2.0, 0.05))
        σ = 2λ * τ
        U = prepare_interaction(ContactInteraction(g0; rmax = 2.0, ngrid = 200), 2, τ, λ)
        worst = 0.0
        for (r, r′) in ((0.15, 0.2), (0.3, 0.3), (0.5, 0.25), (0.6, 0.7)), θ in (0.0, π / 3, π / 2, 2π / 3, 5π / 6, π)
            dd = r^2 + r′^2 - 2r * r′ * cos(θ)
            reference = max(0.0, exp(-dd / (4σ)) + 4π * σ * contact_scattering_reference(g0, σ, r, r′))
            worst = max(worst, abs(tabulated(U, r, r′, θ, τ, λ) - reference))
        end
        @test worst < 5.0e-4
    end
end

# Lowest s-wave levels of two particles in the unit trap (λ = 1/2) from the m = 0 channel of
# the relative transfer matrix ρ_pair(r, r′; τ) e^{-τ(V(r) + V(r′))/2}, V(r) = r²/4, on a
# graded radial grid from the hard core to `rhi`.
function swave_levels(U, τ; n = 300, rhi = 6.0, nθ = 96)
    λ, σ = 0.5, τ
    a = hard_core_radius(U)
    xs = ((1:n) .- 0.5) ./ n
    rs = a .+ (rhi - a) .* xs .^ 2
    ws = (rhi - a) .* 2 .* xs ./ n
    A = zeros(n, n)
    for j in 1:n, i in 1:j                  # the upper triangle, which Symmetric reads
        K0 = sum(tabulated(U, rs[i], rs[j], 2π * k / nθ, τ, λ) for k in 0:(nθ - 1)) * 2π / nθ / (4π * σ)
        A[i, j] = sqrt(rs[i] * ws[i] * rs[j] * ws[j]) * K0 * exp(-τ * (rs[i]^2 + rs[j]^2) / 8)
    end
    return -log.(sort(eigvals(Symmetric(A)); rev = true)[1:2]) ./ τ
end

@testset "Trapped contact pair: s-wave levels at finite τ against the exact spectrum" begin
    # σ = 0.05. The trap's primitive action shifts the two levels by at most 1.3·10⁻⁴ here.
    # The hard core and the zero weight the sampler gives where ρ₀ + T < 0 (derivations §10)
    # add a bias: +0.0007 at a/√σ = 0.19 (κ = 0.003), -0.0029 at a/√σ = 0.36 (κ = 0.047),
    # just inside the limit. Each tolerance is that bias with a margin of about 1.5.
    τ = 0.05
    for (g0, tolerance) in ((1.0, 3.0e-4), (2.0, 1.0e-3), (2.494, 4.5e-3))
        U = prepare_interaction(ContactInteraction(g0; rmax = 2.5, ngrid = 200), 2, τ, 0.5)
        exact = contact_swave_levels(exp(-2π / g0); nmax = 2)[1:2]
        @test all(abs.(swave_levels(U, τ) .- exact) .< tolerance)
    end
end
