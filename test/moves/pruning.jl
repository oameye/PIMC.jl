using PathIntegralMonteCarlo, Test
import PathIntegralMonteCarlo: pair_action, pair_action_derivative
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))

# The contact interaction with its finite range, forwarded through a user-defined type that
# keeps the default infinite range, so no particle pair is ever skipped: every move lists
# every particle as near and evaluates, reads and stores the pair action of all of them.
struct Unpruned <: PathIntegralMonteCarlo.AbstractInteraction
    U::PathIntegralMonteCarlo.ContactPropagator
end
pair_action(w::Unpruned, rr, rr′, dd, τ, λ) = pair_action(w.U, rr, rr′, dd, τ, λ)
pair_action_derivative(w::Unpruned, rr, rr′, dd, τ, λ) = pair_action_derivative(w.U, rr, rr′, dd, τ, λ)
PathIntegralMonteCarlo.is_exact_propagator(w::Unpruned) = PathIntegralMonteCarlo.is_exact_propagator(w.U)

canonical_moves() = (Displace(1.0), Reshape(6), Permute(6))
worm_moves() = (Displace(1.0), Reshape(6), OpenClose(8), AdvanceRecede(4), Swap(6))

# A short contact range in a trap (most pairs in range), and in a homogeneous box of 24
# bosons, where a move lists a few of them as near. The grand-canonical chain inserts and
# removes worldlines next to listed and unlisted particles.
trap(U; seed) = System(HarmonicTrap(1.0), U; N = 8, M = 16, β = 2.0, L = 12.0, λ = 0.5, seed, initial_extent = 3.0)
box(U; seed) = System(NoPotential(), U; N = 24, M = 16, β = 2.0, L = 10.0, λ = 0.5, seed)
grand_canonical(U; seed) = System(
    NoPotential(), U; N = 12, M = 16, β = 2.0, L = 8.0, λ = 0.5, seed, ensemble = GrandCanonical(0.5; capacity = 40),
)

# The chain after `steps` steps, with a check of the cached pair actions, the zeros of
# out-of-range pairs and absent links included, after every 100. A stale cache that changes
# the chain between checks also breaks the bit-identical comparison of the two chains.
function chain(build, U, moves; seed, steps)
    s = build(U; seed)
    energy = ThermodynamicEnergy(s)
    thermalise!(s, moves; steps = steps ÷ 4)
    for _ in 1:(steps ÷ 100)
        measure!(s, moves, (energy,); steps = 100, every = 1)
        PathIntegralMonteCarlo.check_invariants(s)
    end
    return (;
        positions = copy(positions(s)), permutation = collect(permutation(s)), N = nparticles(s),
        energy = estimate(energy), attempts = map(attempts, moves), rates = map(acceptance_rate, moves),
    )
end

U = PathIntegralMonteCarlo.prepare_interaction(ContactInteraction(2.0; rmax = 0.6, ngrid = 24), 2, 2.0 / 16, 0.5)

# X = (r1 + r2)/sqrt(2) and Y = (r1 - r2)/sqrt(2) separate the harmonic and free actions;
# exchange sends Y to -Y. The box suppresses image and trap-boundary corrections below the
# numerical grid error. The radial grid resolves the contact core without a Cartesian grid.
function trapped_contact_pair_partition(U, g0, k, β, M, λ; nr, nangle, extent)
    τ = β / M
    rmin = exp(-2π / g0) / sqrt(2)
    rcut = PathIntegralMonteCarlo.interaction_range(U) / sqrt(2)
    ncore = round(Int, nr * (rcut - rmin) / (extent - rmin))
    ntail = nr - ncore
    dr_core, dr_tail = (rcut - rmin) / ncore, (extent - rcut) / ntail
    radii = vcat(
        range(rmin + dr_core / 2; step = dr_core, length = ncore),
        range(rcut + dr_tail / 2; step = dr_tail, length = ntail),
    )
    drs = vcat(fill(dr_core, ncore), fill(dr_tail, ntail))
    angles = range(0.0; step = 2π / nangle, length = nangle)
    points = [(r * cos(θ), r * sin(θ)) for θ in angles for r in radii]
    weights = [r * dr * (2π / nangle) for θ in angles for (r, dr) in zip(radii, drs)]
    radii2 = [2(x^2 + y^2) for (x, y) in points]
    potential = [k * (x^2 + y^2) / 2 for (x, y) in points]
    T = zeros(length(points), length(points))
    for j in eachindex(points), i in eachindex(points)
        x, y = points[i]
        x′, y′ = points[j]
        dx, dy = x′ - x, y′ - y
        u = PathIntegralMonteCarlo.pair_action(U, radii2[i], radii2[j], 2(dx^2 + dy^2), τ, λ)
        T[i, j] = sqrt(weights[i] * weights[j]) * exp(
            -τ * (potential[i] + potential[j]) / 2 - (dx^2 + dy^2) / (4λ * τ) + u,
        ) / (4π * λ * τ)
    end
    power = T^M
    identity = sum(power[i, i] for i in eachindex(points))
    exchanged = sum(
        power[ir + nr * (mod1(j + nangle ÷ 2, nangle) - 1), ir + nr * (j - 1)]
            for j in 1:nangle for ir in 1:nr
    )
    z_cm = exp(2mode_lnz(periodic(M), τ, sqrt(k)))
    return z_cm * (identity + exchanged) / 2
end

@testset "Skipping out-of-range pairs leaves the chain bit-identical ($name, $moves)" for
    (name, build, steps) in (("trap", trap, 1_500), ("box", box, 1_500)),
        moves in (canonical_moves, worm_moves)

    @test PathIntegralMonteCarlo.interaction_range(U) ≈ 0.6
    pruned, unpruned = chain(build, U, moves(); seed = 11, steps), chain(build, Unpruned(U), moves(); seed = 11, steps)
    @test pruned == unpruned
    @test all(>(0), pruned.rates)   # every move, the worm moves included, was accepted
end

@testset "Skipping out-of-range pairs leaves the grand-canonical chain bit-identical" begin
    moves() = (Displace(1.0), Reshape(6), OpenClose(8; sector_weight = 0.3), AdvanceRecede(4), Swap(6))
    pruned = chain(grand_canonical, U, moves(); seed = 11, steps = 1_500)
    unpruned = chain(grand_canonical, Unpruned(U), moves(); seed = 11, steps = 1_500)
    @test pruned == unpruned
    @test all(>(0), pruned.rates)
    @test pruned.N != 12   # worldlines were inserted or removed
end

@testset "Pruned ContactInteraction preserves grand-canonical stationarity" begin
    β, M, L, λ, μ, k = 3.0, 3, 12.0, 0.5, 1.5, 1.0
    τ = β / M
    g0 = 4.0
    U = PathIntegralMonteCarlo.prepare_interaction(ContactInteraction(g0; rmax = 1.5, ngrid = 48), 2, τ, λ)
    z2_coarse = trapped_contact_pair_partition(U, g0, k, β, M, λ; nr = 40, nangle = 16, extent = 4.0)
    z2_fine = trapped_contact_pair_partition(U, g0, k, β, M, λ; nr = 48, nangle = 16, extent = 4.0)
    @test isapprox(z2_fine, z2_coarse; rtol = 0.02)
    z2 = z2_fine + (z2_fine - z2_coarse) / ((48 / 40)^2 - 1)
    z1 = exp(2mode_lnz(periodic(M), τ, sqrt(k)))
    exact = grand_canonical_weights([1.0, z1, z2], β, μ)
    exact_N = sum(n * exact[n + 1] for n in 0:2)

    s = System(
        HarmonicTrap(k), U; N = 1, M, β, L, λ, seed = 63,
        ensemble = GrandCanonical(μ; capacity = 2),
    )
    moves = (
        Displace(1.0), Reshape(2), OpenClose(2; sector_weight = 0.3, weight = 20),
        AdvanceRecede(2), Swap(2),
    )
    number = ParticleNumber(s)
    thermalise!(s, moves; steps = 50_000)
    measure!(s, moves, (number,); steps = 500_000, every = 10)
    probabilities = distribution(number)

    @test PathIntegralMonteCarlo.interaction_range(U) ≈ 1.5
    @test agrees(estimate(number), exact_N)
    @test agrees((probabilities.mean[3], probabilities.error[3]), exact[3])
end

# Long exchange cycles in a dense box, with Displace dominating the chain: a shifted cycle has
# members out of range of each other, whose links the move skips, and Permute exchanges tails
# next to particles out of range of both worldlines.
@testset "Skipping out-of-range pairs within a shifted cycle leaves the chain bit-identical" begin
    seed = 11
    dense(U; seed) = System(NoPotential(), U; N = 24, M = 16, β = 2.0, L = 7.0, λ = 0.5, seed)
    function cycles_chain(U)
        s = dense(U; seed)
        moves = (Displace(1.0; weight = 4), Reshape(6), Permute(6))
        cycles = PermutationCycles(s)
        thermalise!(s, moves; steps = 1_000)
        for _ in 1:15
            measure!(s, moves, (cycles,); steps = 100, every = 1)
            PathIntegralMonteCarlo.check_invariants(s)
        end
        lengths, fractions = distribution(cycles)
        return (; positions = copy(positions(s)), permutation = collect(permutation(s)), long = sum(fractions[4:end]))
    end
    pruned, unpruned = cycles_chain(U), cycles_chain(Unpruned(U))
    @test pruned == unpruned
    @test pruned.long > 0.1   # a tenth of the particles sat in cycles of four or more
end
