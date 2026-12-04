# Numerical validation of docs/derivations.md §12.8 and §12.10: OpenClose in the grand-canonical
# ensemble, where it also inserts and removes worldlines, and AdvanceRecede, which there also
# advances and recedes the worm by whole worldlines, leave the exact distribution of N
# invariant. One of them carries most of the selection weight; the references are the exact finite-M
# canonical partition functions and energies of n = 0..capacity particles, weighted by
# e^{βμn} and cut off at the capacity like the sampled ensemble. In the cases that also test
# P(N), the probabilities of N = 0..K-1 from independent replicas are compared with the exact
# ones by Hotelling's test (helpers/distributions.jl), which needs no autocorrelation model.
using PIMC, Test
include(joinpath(@__DIR__, "..", "helpers", "distributions.jl"))

insert_dominated(s) = (OpenClose(nslices(s) ÷ 2; weight = 4), AdvanceRecede(3), Swap(4), Reshape(4), Displace(1.0))

# AdvanceRecede carries most of the weight, and Swap builds the exchange cycles in which a
# whole worldline is advanced and receded (docs/derivations.md §12.10): in every case below
# these steps make 0.8 to 4.6 times as many changes of N as Insert and Remove.
worldline_dominated(s) = (OpenClose(nslices(s) ÷ 2), AdvanceRecede(3; weight = 8), Swap(4; weight = 2), Reshape(4), Displace(1.0))

function grand_canonical_run(s; steps = 400_000, moves = insert_dominated(s))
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

# P(N) for N = 0..K-1 against the exact distribution, over 40 replicas built by `build(seed)`.
# The probabilities beyond K - 1 are left out, so that no bin is fixed by the others.
function compare_distribution(build, exact, K; steps, moves = insert_dominated)
    x = reduce(
        hcat, map(1:40) do r
            s = build(500 + r)
            n = first(grand_canonical_run(s; steps, moves = moves(s)))
            distribution(n).mean[1:K]
        end
    )
    p, F = hotelling(x, exact.P[1:K])
    @info "P(N), N < $K" F p
    return @test p > P_MIN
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
# The case is built to see W: W - V = (τ²/24)x² grows as τ³ per inserted worldline, so τ = 2.
# The tail is drawn from the one-particle cloud (σ ≈ 0.71), so the insert ratio, which carries
# 1/q(x) rather than L^d, stays near one and the min(1, ·) of the acceptance does not hide the
# correction. The box stays at L = 10, where the minimum-image links of τ = 2 do not bias the
# trap (at L = 6 they do, by a few per cent), and one dimension keeps the chain cheap enough to
# run long. Weighing the beads of an inserted worldline with V instead of W moves ⟨N⟩ from
# 0.89 to 1.49 ± 0.05, eleven standard errors.
@testset "Ideal bosons in a trap, Takahashi-Imada" begin
    β, M, d, μ, capacity, L = 8.0, 4, 1, 0.4, 8, 10.0
    τ, ω = β / M, sqrt(ti_scale(β / M))
    Z, E = ideal_boson_ladder(k -> exp(d * mode_lnz(periodic(k * M), τ, ω)), k -> d * k * ti_mode_energy(periodic(k * M), τ, k * M), capacity)
    exact = grand_canonical_moments(Z, E, β, μ; V = L^d)
    s = System(HarmonicTrap(1.0); N = 1, M, β, L, dim = d, action = TakahashiImada(), seed = 74, ensemble = GrandCanonical(μ; capacity))
    compare(grand_canonical_run(s; steps = 2_000_000), exact)
end

# A small cloud in a large box, the case for which Insert draws the tail from the thermal
# cloud of the trap instead of uniformly in the box (docs/derivations.md §12.8): the cloud is
# about a disc of radius 1.5 in a box of side 40, which a uniform tail would hit in one
# attempt of about 200.
@testset "Ideal bosons, a small trapped cloud in a large box" begin
    β, M, d, μ, capacity, L = 1.0, 10, 2, 0.0, 8, 40.0
    τ = β / M
    Z, E = ideal_boson_ladder(
        k -> exp(d * mode_lnz(periodic(k * M), τ, 1.0)), k -> d * k * mode_energy(periodic(k * M), τ, 1.0, k * M), capacity,
    )
    exact = grand_canonical_moments(Z, E, β, μ; V = L^d)
    build(seed) = System(HarmonicTrap(1.0); N = 1, M, β, L, dim = d, seed, ensemble = GrandCanonical(μ; capacity))
    compare(grand_canonical_run(build(75)), exact)
    compare_distribution(build, exact, 4; steps = 200_000)
end

# Two bosons with a harmonic pair interaction at most: N = 0, 1, 2, so the pair action of an
# inserted or removed worldline enters every transition between one and two particles.
@testset "Interacting bosons in a trap, capacity two" begin
    β, M, d, μ, κ, L = 1.0, 10, 1, 1.5, 3.0, 12.0
    Z = harmonic_boson_ladder(β, M, d; κ)[1:3]
    E = [0.0, exact_energy_1(β, M, d), exact_energy_2(β, M, d; κ, bosons = true)]
    exact = grand_canonical_moments(Z, E, β, μ; V = L^d)
    s = System(HarmonicTrap(1.0), HarmonicInteraction(κ); N = 1, M, β, L, dim = d, seed = 72, ensemble = GrandCanonical(μ; capacity = 2))
    compare(grand_canonical_run(s), exact)
end

# Without a potential the inserted worldline is weighed by the volume and the kinetic terms
# alone, and its tail is drawn uniformly in the box; z_k is the momentum sum on the ring and
# holds at every M.
@testset "Free bosons on a ring" begin
    β, M, d, μ, λ, capacity, L = 1.0, 8, 1, 0.0, 0.5, 8, 3.0
    q2(m) = λ * (2π * m / L)^2
    z(k) = sum(exp(-k * β * q2(m)) for m in -200:200)^d
    ε(k) = d * sum(k * q2(m) * exp(-k * β * q2(m)) for m in -200:200) / z(k)^(1 / d)
    Z, E = ideal_boson_ladder(z, ε, capacity)
    exact = grand_canonical_moments(Z, E, β, μ; V = L^d)
    build(seed) = System(NoPotential(); N = 1, M, β, L, dim = d, λ, seed, ensemble = GrandCanonical(μ; capacity))
    compare(grand_canonical_run(build(73)), exact)
    compare_distribution(build, exact, capacity; steps = 200_000)
    # The flat trap is the same system, but its type draws the tail from a Gaussian, of the
    # box width since the cloud of k = 0 is infinite. Wrapped into the ring it is uniform to
    # 10⁻⁸; without the sum over the images of the tail its density would vary by 12 %.
    flat = System(HarmonicTrap(0.0); N = 1, M, β, L, dim = d, λ, seed = 76, ensemble = GrandCanonical(μ; capacity))
    compare(grand_canonical_run(flat), exact)
end

# AdvanceRecede by whole worldlines dominating, on systems like those above: N changes largely inside
# exchange cycles. Each factor of its acceptance is needed: without n/(n + 1) ⟨N⟩ moves by 8
# to 18 standard errors in every case, without e^{βμ} by 8.6 to 62 where μ ≠ 0, and weighing
# the advanced and receded beads with V instead of W moves ⟨N⟩ of the Takahashi-Imada case
# from 0.89 to 2.2 ± 0.12. Leaving out the pair action of the new links against the particle
# the advance starts from moves ⟨N⟩ of the interacting case by 9.8 standard errors;
# that case has capacity three, where every advance from N = 3 is refused, and the ring's
# P(N) is tested by Hotelling's test.
@testset "AdvanceRecede by whole worldlines" begin
    @testset "Ideal bosons in a two-dimensional trap" begin
        β, M, d, μ, capacity, L = 1.0, 10, 2, 1.0, 12, 10.0
        τ = β / M
        Z, E = ideal_boson_ladder(
            k -> exp(d * mode_lnz(periodic(k * M), τ, 1.0)), k -> d * k * mode_energy(periodic(k * M), τ, 1.0, k * M), capacity,
        )
        exact = grand_canonical_moments(Z, E, β, μ; V = L^d)
        s = System(HarmonicTrap(1.0); N = 1, M, β, L, dim = d, seed = 81, ensemble = GrandCanonical(μ; capacity))
        compare(grand_canonical_run(s; moves = worldline_dominated(s)), exact)
    end
    @testset "Ideal bosons in a trap, Takahashi-Imada" begin
        β, M, d, μ, capacity, L = 8.0, 4, 1, 0.4, 8, 10.0
        τ, ω = β / M, sqrt(ti_scale(β / M))
        Z, E = ideal_boson_ladder(k -> exp(d * mode_lnz(periodic(k * M), τ, ω)), k -> d * k * ti_mode_energy(periodic(k * M), τ, k * M), capacity)
        exact = grand_canonical_moments(Z, E, β, μ; V = L^d)
        s = System(HarmonicTrap(1.0); N = 1, M, β, L, dim = d, action = TakahashiImada(), seed = 84, ensemble = GrandCanonical(μ; capacity))
        compare(grand_canonical_run(s; steps = 1_000_000, moves = worldline_dominated(s)), exact)
    end
    # up to three bosons with a harmonic pair interaction in two dimensions: an advanced or
    # receded worldline interacts with the rest of its own cycle and, from N = 2 on, with a
    # particle outside it, and every one of those pair terms enters the acceptance
    @testset "Interacting bosons in a trap, capacity three" begin
        β, M, d, μ, κ, L, capacity = 1.0, 10, 2, 1.0, 2.0, 12.0, 3
        Z = harmonic_boson_ladder(β, M, d; κ)
        E = [0.0, exact_energy_1(β, M, d), exact_energy_2(β, M, d; κ, bosons = true), first(exact_3bosons(β, M, d; κ))]
        exact = grand_canonical_moments(Z, E, β, μ; V = L^d)
        s = System(HarmonicTrap(1.0), HarmonicInteraction(κ); N = 1, M, β, L, dim = d, seed = 82, ensemble = GrandCanonical(μ; capacity))
        compare(grand_canonical_run(s; moves = worldline_dominated(s)), exact)
    end
    @testset "Free bosons on a ring" begin
        β, M, d, μ, λ, capacity, L = 1.0, 8, 1, 0.0, 0.5, 8, 3.0
        q2(m) = λ * (2π * m / L)^2
        z(k) = sum(exp(-k * β * q2(m)) for m in -200:200)^d
        ε(k) = d * sum(k * q2(m) * exp(-k * β * q2(m)) for m in -200:200) / z(k)^(1 / d)
        Z, E = ideal_boson_ladder(z, ε, capacity)
        exact = grand_canonical_moments(Z, E, β, μ; V = L^d)
        build(seed) = System(NoPotential(); N = 1, M, β, L, dim = d, λ, seed, ensemble = GrandCanonical(μ; capacity))
        s = build(83)
        compare(grand_canonical_run(s; moves = worldline_dominated(s)), exact)
        compare_distribution(build, exact, capacity; steps = 200_000, moves = worldline_dominated)
    end
end
