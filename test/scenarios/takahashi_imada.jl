# The Takahashi-Imada action against exact results at a fixed number of beads
# (docs/derivations.md §17). In the harmonic trap the effective potential is again harmonic,
# so the energy, the cycle fractions and the pair distance have closed forms; in the optical
# lattice the reference is the transfer matrix of one particle on a grid. The time steps
# are large, so that the two actions differ by many standard errors.
using PathIntegralMonteCarlo, Test
using PathIntegralMonteCarlo: potential, virial, potential_and_gradient!, hessian!
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "transfer_matrix.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))

@testset "The exact energy converges as τ⁴" begin
    β, exact = 4.0, coth(2.0) / 2
    primitive(M) = abs(mode_energy(periodic(M), β / M, 1.0, M) - exact)
    fourth(M) = abs(ti_mode_energy(periodic(M), β / M, M) - exact)
    @test log2(primitive(32) / primitive(64)) ≈ 2 atol = 0.01
    @test log2(fourth(32) / fourth(64)) ≈ 4 atol = 0.01
    @test fourth(8) < primitive(64)
end

# The runs are long enough that the estimates lie far from the primitive energy: over 17 seeds
# on the cluster the separation was 12.8 ± 1.2 (thermodynamic) and 10.3 ± 1.1 (virial)
# errors in two dimensions, 14.3 ± 0.9 and 9.4 ± 1.0 in three, the smallest 7.5. A
# Takahashi-Imada estimate that fell back to the primitive action would pass a check of four
# errors with probability 6·10⁻⁵, and the correct one fails it with a probability below 10⁻⁷.
@testset "Harmonic trap, one particle, $dim dimensions" for (dim, β, M, steps, seed) in
    ((2, 4.0, 8, 400_000, 51), (3, 2.0, 4, 800_000, 52))
    s = System(HarmonicTrap(1.0); N = 1, M, β, L = 200.0, dim, action = TakahashiImada(), seed)
    E, Ev = sample!(s, canonical_moves(s), (ThermodynamicEnergy(s), VirialEnergy(s)); steps)
    exact = dim * ti_mode_energy(periodic(M), β / M, M)
    @info "Takahashi-Imada, N=1, dim=$dim" exact energy = estimate(E) virial = estimate(Ev) primitive = exact_energy_1(β, M, dim)
    @test agrees(estimate(E), exact)
    @test !agrees(estimate(E), exact_energy_1(β, M, dim))
    @test agrees(estimate(Ev), exact)
    @test !agrees(estimate(Ev), exact_energy_1(β, M, dim))
end

@testset "Harmonic trap, $N bosons, $name moves" for (N, name, build, seed) in
    ((2, "canonical", canonical_moves, 53), (3, "canonical", canonical_moves, 54), (3, "worm", worm_moves, 55))
    β, M = 3.0, 6
    s = System(HarmonicTrap(1.0); N, M, β, L = 200.0, action = TakahashiImada(), seed)
    E, Ev, C, G = sample!(
        s, build(s), (ThermodynamicEnergy(s), VirialEnergy(s), PermutationCycles(s), PairDistance(s; rmax = 6.0));
        thermalisation = 30_000, steps = 500_000,
    )
    exact, fractions = ti_trapped_bosons(β, M, 2, N)
    _, sampled = distribution(C)
    @info "Takahashi-Imada, N=$N bosons, $name moves" exact energy = estimate(E) virial = estimate(Ev) exchange = estimate(C) exact_exchange = 1 - fractions[1]
    @test agrees(estimate(E), exact)
    @test agrees(estimate(Ev), exact)
    @test !agrees(estimate(E), first(trapped_bosons(β, M, 2, N)))
    @test agrees(estimate(C), 1 - fractions[1])
    @test sampled ≈ fractions atol = 0.02
    if N == 2
        @info "Takahashi-Imada, pair distance at the shifted beads" exact = ti_pair_r2(β, M, 2; κ = 0.0, bosons = true) sampled = estimate(G)
        @test agrees(estimate(G), ti_pair_r2(β, M, 2; κ = 0.0, bosons = true))
        @test !agrees(estimate(G), exact_pair_r2(β, M, 2; κ = 0.0, bosons = true))
    end
end

# A trap is needed for the virial estimator; inside it the lattice makes the problem
# non-Gaussian, so the Hessian term of the estimator is tested where it does not reduce to a
# multiple of the trap's.
struct TrappedLattice <: PathIntegralMonteCarlo.AbstractPotential
    trap::HarmonicTrap
    lattice::OpticalLattice
end
PathIntegralMonteCarlo.is_confining(::TrappedLattice) = true
PathIntegralMonteCarlo.cloud_size(V::TrappedLattice, λ::Float64, β::Float64) = PathIntegralMonteCarlo.cloud_size(V.trap, λ, β)
PathIntegralMonteCarlo.has_gradient(::TrappedLattice) = true
PathIntegralMonteCarlo.has_hessian(::TrappedLattice) = true
PathIntegralMonteCarlo.potential(V::TrappedLattice, x::AbstractVector{Float64}) = potential(V.trap, x) + potential(V.lattice, x)
PathIntegralMonteCarlo.virial(V::TrappedLattice, x::AbstractVector{Float64}) = virial(V.trap, x) + virial(V.lattice, x)
function PathIntegralMonteCarlo.potential_and_gradient!(g::AbstractVector{Float64}, V::TrappedLattice, x::AbstractVector{Float64})
    gl = zeros(2)
    v = potential_and_gradient!(g, V.trap, x) + potential_and_gradient!(gl, V.lattice, x)
    g .+= gl
    return v
end
function PathIntegralMonteCarlo.hessian!(H::AbstractMatrix{Float64}, V::TrappedLattice, x::AbstractVector{Float64})
    Hl = zeros(2, 2)
    hessian!(H, V.trap, x)
    H .+= hessian!(Hl, V.lattice, x)
    return H
end

# The lattice of the tests below: a period of 2 along the box axes, depth 20.
lattice() = OpticalLattice(-20.0, lattice_angles(1); scale = 0.5)

@testset "Optical lattice, the exact energy converges as τ² and τ⁴" begin
    # Each grid resolves the link of its M: against 56 points per coordinate the energies
    # differ by 10⁻¹³ (M = 8 on 32 points), 2·10⁻¹² (M = 16 on 40) and 9·10⁻⁹ (M = 32 on 48),
    # against an energy difference E₁₆ - E₃₂ of 7·10⁻⁶ for the fourth-order action.
    β, L, λ = 0.8, 2.0, 0.05
    energies(action) = [transfer_matrix(lattice(), L, λ, β / M, M; n, dim = 2, action).energy for (M, n) in ((8, 32), (16, 40), (32, 48))]
    order(E) = log2((E[1] - E[2]) / (E[2] - E[3]))
    @test order(energies(Primitive())) ≈ 2 atol = 0.1
    @test order(energies(TakahashiImada())) ≈ 4 atol = 0.25
end

@testset "Optical lattice, one particle, $(nameof(typeof(action))), M = $M" for (action, M, seed) in
    ((Primitive(), 4, 56), (TakahashiImada(), 4, 57), (TakahashiImada(), 8, 58))
    # on 32 points per coordinate both energies lie within 4·10⁻¹³ of those on 40 for M = 4, 8
    β, L, λ = 0.8, 2.0, 0.05
    other = action isa Primitive ? TakahashiImada() : Primitive()
    exact = transfer_matrix(lattice(), L, λ, β / M, M; n = 32, dim = 2, action).energy
    wrong = transfer_matrix(lattice(), L, λ, β / M, M; n = 32, dim = 2, action = other).energy
    s = System(lattice(); N = 1, M, β, L, λ, action, seed)
    (E,) = sample!(s, canonical_moves(s), (ThermodynamicEnergy(s),); steps = 400_000)
    @info "Optical lattice, one particle" action M exact other = wrong energy = estimate(E)
    @test agrees(estimate(E), exact)
    @test !agrees(estimate(E), wrong)
end

@testset "Trapped lattice, one particle, virial and thermodynamic energy" begin
    # five periods of the lattice; the half side is six cloud sizes of the trap (0.81)
    # At n = 56 the energy differs from n = 72 by 5.5e-6, below 1/100 of the run's 4.4e-3 error;
    # n = 64 differs from 72 by 1.2e-6.
    β, M, L, λ = 2.0, 4, 10.0, 0.5
    V = TrappedLattice(HarmonicTrap(1.0), OpticalLattice(-2.0, lattice_angles(1); scale = 0.5))
    exact = transfer_matrix(V, L, λ, β / M, M; n = 56, dim = 2, action = TakahashiImada()).energy
    wrong = transfer_matrix(V, L, λ, β / M, M; n = 56, dim = 2, action = Primitive()).energy
    s = System(V; N = 1, M, β, L, λ, action = TakahashiImada(), seed = 59)
    E, Ev = sample!(s, canonical_moves(s), (ThermodynamicEnergy(s), VirialEnergy(s)); steps = 400_000)
    @info "Trapped lattice, Takahashi-Imada" exact primitive = wrong energy = estimate(E) virial = estimate(Ev)
    @test agrees(estimate(E), exact)
    @test agrees(estimate(Ev), exact)
    @test !agrees(estimate(Ev), wrong)
end

function ti_boson_observable_references(V, L, λ, τ, M, k; n, nbins)
    x, T, _, P = transfer_operators(p -> bead_terms(TakahashiImada(), V, p, τ, λ), L, λ, τ, M; n, dim = 1)
    P = P * T
    P2 = P * P
    Z = sum(P[i, i] for i in axes(P, 1))^2 + sum(P2[i, i] for i in axes(P2, 1))
    Δ = L / nbins
    function observables(scale)
        positions = mod.(scale .* x .+ L / 2, L) .- L / 2
        density, r2 = zeros(nbins), 0.0
        # The equal-time two-boson weight is P(x, x)P(y, y) + P(x, y)².
        for i in eachindex(x), j in eachindex(x)
            probability = (P[i, i] * P[j, j] + P[i, j]^2) / Z
            bi = clamp(floor(Int, (positions[i] + L / 2) / Δ) + 1, 1, nbins)
            bj = clamp(floor(Int, (positions[j] + L / 2) / Δ) + 1, 1, nbins)
            density[bi] += probability / Δ
            density[bj] += probability / Δ
            d = mod(positions[i] - positions[j] + L / 2, L) - L / 2
            r2 += probability * d^2
        end
        return density, r2
    end
    shifted_scale = 1 + τ^2 * λ * k / 6
    return observables(shifted_scale), observables(1.0)
end

@testset "Shifted density and pair distance with coarse Takahashi-Imada links" begin
    β, M, L, λ, k, nbins = 16.0, 8, 3.4, 0.5, 40.0, 24
    τ = β / M
    shifted, unshifted = ti_boson_observable_references(HarmonicTrap(k), L, λ, τ, M, k; n = 1032, nbins)
    s = System(HarmonicTrap(k); N = 2, M, β, L, λ, dim = 1, action = TakahashiImada(), seed = 60)
    moves = canonical_moves(s)
    G = PairDistance(s)
    thermalise!(s, moves; steps = 20_000)
    batches = map(1:20) do _
        d = Density(s; nbins)
        measure!(s, moves, (d, G); steps = 25_000)
        distribution(d).mean
    end
    mean = sum(batches) / length(batches)
    error = sqrt.(sum(b -> (b .- mean) .^ 2, batches) / (length(batches) * (length(batches) - 1)))
    resolved = findall(>(0.01), shifted[1])
    χ²(profile) = sum(abs2, (mean[resolved] .- profile[resolved]) ./ error[resolved])
    dof = length(resolved)
    image_probability = inv(1 + 2sum(exp(-n^2 * L^2 / (4λ * τ)) for n in 1:4))
    @info "Takahashi-Imada shifted observables with coarse links" dof image_probability max_density_error = maximum(error[resolved]) density_chi2 = χ²(shifted[1]) plain_density_chi2 = χ²(unshifted[1]) pair_distance = estimate(G) exact_pair_distance = shifted[2] plain_pair_distance = unshifted[2]
    @test image_probability < 0.92
    @test χ²(shifted[1]) < dof + 4 * sqrt(2dof)
    @test χ²(unshifted[1]) > dof + 8 * sqrt(2dof)
    @test agrees(estimate(G), shifted[2])
    @test !agrees(estimate(G), unshifted[2])
end

@testset "Contact pair in the trap: the coupling to the trap is corrected" begin
    # For two particles the pair propagator is exact for T + U, and U commutes with V, so
    # the correction (τ²λ/12)|∇V|² is the whole Takahashi-Imada correction (derivations
    # §17). No finite-M closed form exists, so the reference is the continuum energy: at
    # M = 3 the action lies (-5.8 ± 1.6)·10⁻⁴ from it (4.8·10⁹ steps), far below the
    # statistical error here, and the primitive action 0.048 below it, 9.8 errors of this run. The test separates
    # the two actions, but not fourth from second order: its error of about 0.005 admits a
    # residual τ² term of up to a third of the primitive error. The order rests on the long
    # runs of derivations §17.
    include(joinpath(@__DIR__, "..", "helpers", "contact.jl"))
    β, M, g0 = 1.0, 3, 2.0
    exact = exact_contact_energy(β, g0; bosons = false)
    U = PathIntegralMonteCarlo.prepare_interaction(ContactInteraction(g0; rmax = 2.5, ngrid = 160), 2, β / M, 0.5)
    E = map(((Primitive(), 61), (TakahashiImada(), 62))) do (action, seed)
        s = System(HarmonicTrap(1.0), U; N = 2, M, β, L = 16.0, seed, initial_extent = 2.0, action)
        (e,) = sample!(s, (Displace(1.0), Reshape(2)), (ThermodynamicEnergy(s),); thermalisation = 50_000, steps = 2_000_000)
        estimate(e)
    end
    @info "Contact pair, M = 3" exact primitive = E[1] takahashi_imada = E[2]
    @test agrees(E[2], exact)
    @test !agrees(E[1], exact)
end

@testset "Coarse links on a short ring, $name" for (name, N, build, seed) in (
        ("one particle", 1, s -> (Displace(0.2), Reshape(3)), 63),
        ("two bosons", 2, s -> (Displace(0.2), Reshape(3), Permute(2)), 64),
    )
    # The thermal length of one time step is 1.41 on a ring of L = 3.4, so the other images
    # of a link carry weight (docs/derivations.md §1, §8, §9): with nearest-image links the
    # exact energy of one particle would read 0.964 against 0.820. The half side is six
    # cloud sizes of the stiff trap (0.281), so the density vanishes at the faces as the
    # virial estimator needs. The action's correction lies in the potential term and the
    # image treatment in the link terms, so the two compose; the reference sums the images
    # of every link. W = (k/2)(1 + τ²λk/6)x² is 14 times the trap here, so the primitive
    # references lie far off, and its narrow beads need the grid of 128 points (converged
    # to 10⁻⁸).
    β, M, L, λ, k = 16.0, 8, 3.4, 0.5, 40.0
    τ = β / M
    ring(action, beads) = transfer_matrix(HarmonicTrap(k), L, λ, τ, beads; n = 128, dim = 1, action)
    reference(action) = ideal_bosons(c -> exp(ring(action, c * M).lnz), c -> c * ring(action, c * M).energy, N)
    exact, fractions = reference(TakahashiImada())
    primitive, _ = reference(Primitive())
    s = System(HarmonicTrap(k); N, M, β, L, λ, dim = 1, action = TakahashiImada(), seed)
    E, Ev, C = sample!(s, build(s), (ThermodynamicEnergy(s), VirialEnergy(s), PermutationCycles(s)); steps = 500_000)
    @info "Takahashi-Imada, coarse links, $name" exact primitive energy = estimate(E) virial = estimate(Ev) exchange = estimate(C) exact_exchange = 1 - fractions[1]
    @test agrees(estimate(E), exact)
    @test agrees(estimate(Ev), exact)
    @test !agrees(estimate(E), primitive)
    @test !agrees(estimate(Ev), primitive)
    N > 1 && @test agrees(estimate(C), 1 - fractions[1])
end
