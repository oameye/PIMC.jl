# Numerical validation of docs/derivations.md §12.8: OpenClose in the grand-canonical ensemble,
# where it also inserts and removes worldlines, leaves the exact distribution of N invariant.
# OpenClose carries most of the selection weight; the references are the exact finite-M
# canonical partition functions and energies of n = 0..capacity particles, weighted by
# e^{βμn} and cut off at the capacity like the sampled ensemble.
using PIMC, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))

function grand_canonical_run(s; steps = 400_000)
    moves = (OpenClose(nslices(s) ÷ 2; weight = 4), AdvanceRecede(3), Swap(4), Reshape(4), Displace(1.0))
    observables = (ParticleNumber(s), Compressibility(s), ThermodynamicEnergy(s))
    thermalise!(s, moves; steps = 20_000)
    measure!(s, moves, observables; steps, every = 10)
    return observables
end

function compare(observables, exact)
    n, κ, E = observables
    @test agrees(estimate(n), exact.N)
    @test agrees(estimate(κ), exact.compressibility)
    return @test agrees(estimate(E), exact.energy)
end

@testset "Ideal bosons in a two-dimensional trap" begin
    β, M, d, μ, capacity, L = 1.0, 10, 2, -0.3, 8, 10.0
    τ = β / M
    Z, E = ideal_boson_ladder(
        k -> exp(d * mode_lnz(periodic(k * M), τ, 1.0)), k -> d * k * mode_energy(periodic(k * M), τ, 1.0, k * M), capacity,
    )
    exact = grand_canonical_moments(Z, E, β, μ; V = L^d)
    s = System(HarmonicTrap(1.0); N = 1, M, β, L, dim = d, seed = 71, ensemble = GrandCanonical(μ; capacity))
    compare(grand_canonical_run(s), exact)
end

# Under the fourth-order action the inserted beads carry W = V + (τ²λ/12)|∇V|², which in the
# unit trap is again harmonic (references.jl, `ti_trapped_bosons`), so Z_N and E_N are exact.
# The case is built to see W: W - V = (τ²/24)x² grows as τ³ per inserted worldline, so τ = 2;
# one dimension keeps the insert ratio, which carries L^d, small enough that the min(1, ·) of
# the acceptance does not hide the correction; and the box stays at L = 10, where the
# minimum-image links of τ = 2 do not bias the trap (at L = 6 they do, by a few per cent). Weighing the inserted beads with V instead of W
# shifts ⟨N⟩ by about 0.5, and a chain this cheap can run long enough to resolve it.
@testset "Ideal bosons in a trap, Takahashi-Imada" begin
    β, M, d, μ, capacity, L = 8.0, 4, 1, 0.4, 8, 10.0
    τ, ω = β / M, sqrt(ti_scale(β / M))
    Z, E = ideal_boson_ladder(k -> exp(d * mode_lnz(periodic(k * M), τ, ω)), k -> d * k * ti_mode_energy(periodic(k * M), τ, k * M), capacity)
    exact = grand_canonical_moments(Z, E, β, μ; V = L^d)
    s = System(HarmonicTrap(1.0); N = 1, M, β, L, dim = d, action = TakahashiImada(), seed = 74, ensemble = GrandCanonical(μ; capacity))
    compare(grand_canonical_run(s; steps = 2_000_000), exact)
end

# Two bosons with a harmonic pair interaction at most: N = 0, 1, 2, so the pair action of an
# inserted or removed worldline enters every transition between one and two particles.
@testset "Interacting bosons in a trap, capacity two" begin
    β, M, d, μ, κ, L = 1.0, 10, 1, 1.5, 3.0, 12.0
    τ, ω = β / M, relative_ω(κ)
    z1 = exp(d * mode_lnz(periodic(M), τ, 1.0))
    centre = d * mode_lnz(periodic(M), τ, 1.0)
    Z2 = (exp(centre + d * mode_lnz(periodic(M), τ, ω)) + exp(centre + d * mode_lnz(antiperiodic(M), τ, ω))) / 2
    Z = [1.0, z1, Z2]
    E = [0.0, exact_energy_1(β, M, d), exact_energy_2(β, M, d; κ, bosons = true)]
    exact = grand_canonical_moments(Z, E, β, μ; V = L^d)
    s = System(HarmonicTrap(1.0), HarmonicInteraction(κ); N = 1, M, β, L, dim = d, seed = 72, ensemble = GrandCanonical(μ; capacity = 2))
    compare(grand_canonical_run(s), exact)
end

# Without a potential the inserted worldline is weighed by the volume and the kinetic terms
# alone; z_k is the momentum sum on the ring and holds at every M.
@testset "Free bosons on a ring" begin
    β, M, d, μ, λ, capacity, L = 1.0, 8, 1, 0.0, 0.5, 8, 3.0
    q2(m) = λ * (2π * m / L)^2
    z(k) = sum(exp(-k * β * q2(m)) for m in -200:200)^d
    ε(k) = d * sum(k * q2(m) * exp(-k * β * q2(m)) for m in -200:200) / z(k)^(1 / d)
    Z, E = ideal_boson_ladder(z, ε, capacity)
    exact = grand_canonical_moments(Z, E, β, μ; V = L^d)
    s = System(NoPotential(); N = 1, M, β, L, dim = d, λ, seed = 73, ensemble = GrandCanonical(μ; capacity))
    compare(grand_canonical_run(s), exact)
end
