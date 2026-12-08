# The G-sector conditional distribution of the worm (docs/derivations.md §12.6): the gap
# distribution P(g | G), the Fourier moments c_q(g) = ⟨cos(2πq(h_a - t_a)/L)⟩ of the head-tail
# displacement, and the head's particle and slice marginals. The first two are sampled through
# worm_head, worm_tail and worm_gap against their exact finite-M values for ideal bosons
# (test/helpers/worm_references.jl); the marginals are uniform by particle-label and time-translation
# symmetry.
#
# No observable reads the Fourier moments of the head-tail displacement, so the chain is
# driven by short measure! calls and the worm is read between them. The systems are those of
# test/moves/worm_normalisation.jl, on which Close is bounded (§12.5), so the replica spread
# is an error bar. The references do not depend on the sector weight, so the move sets of
# worm_moves are thermalised (which tunes the weight) and then frozen by measure!.
using PIMC, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "worm_references.jl"))

"""
Gap distribution and Fourier moments of the head-tail displacement over the G samples of
`replicas` chains in a box of side `L`, with errors from their spread: returns `(P, c)` of `(mean, error)` pairs,
`P[g]` and `c[g, q]` for g = 1..`mbar` and q = 1, 2.
"""
function head_tail_sample(build, moves; mbar, L, replicas = 24, samples = 40_000, thermalisation = 0)
    harmonics = 2
    Ps, cs = zeros(mbar, replicas), zeros(mbar, harmonics, replicas)
    first_system = build(1)
    head_particles = zeros(replicas, nparticles(first_system))
    head_slices = zeros(replicas, nslices(first_system))
    for r in 1:replicas
        s = r == 1 ? first_system : build(r)
        mv = moves(s)
        thermalisation > 0 && thermalise!(s, mv; steps = thermalisation)
        measure!(s, mv, (); steps = 20_000)
        x, d = positions(s), size(positions(s), 1)
        counts, sums = zeros(mbar), zeros(mbar, harmonics)
        particle_counts, slice_counts = zeros(nparticles(s)), zeros(nslices(s))
        for _ in 1:samples
            measure!(s, mv, (); steps = 5)
            sector(s) == Sector.G || continue
            h, t, g = worm_head(s), worm_tail(s), worm_gap(s)
            counts[g] += 1
            particle_counts[h.particle] += 1
            slice_counts[h.slice] += 1
            for q in 1:harmonics, a in 1:d
                sums[g, q] += cos(2π * q * (x[a, h.slice, h.particle] - x[a, t.slice, t.particle]) / L) / d
            end
        end
        nopen = sum(counts)
        nopen > 0 || error("the chain of seed $r took no G-sector samples in $samples observations")
        Ps[:, r] = counts ./ nopen
        cs[:, :, r] = sums ./ counts
        head_particles[r, :] = particle_counts ./ nopen
        head_slices[r, :] = slice_counts ./ nopen
    end
    P, σP = replica_estimates(permutedims(Ps))
    c, σc = replica_estimates(permutedims(reshape(cs, :, replicas)))
    return (;
        P = collect(zip(P, σP)),
        c = reshape(collect(zip(c, σc)), mbar, harmonics),
        particles = head_particles,
        slices = head_slices,
    )
end

# The file makes 90 comparisons, each with an error from 24 replicas, so a deviation follows
# Student's t with 23 degrees of freedom: a 1 % chance of any false alarm needs 4.7 errors per
# comparison, and 5 are allowed.
function compare(name, sampled, exact; nσ = 5)
    P, c = sampled.P, sampled.c
    Pexact, cexact = exact
    pulls = vcat([(P[g][1] - Pexact[g]) / P[g][2] for g in eachindex(P)], vec([(c[i][1] - cexact[i]) / c[i][2] for i in eachindex(c)]))
    @info "head-to-tail, $name" exact_gap = repr(round.(Pexact; sigdigits = 4)) exact_moments = repr(round.(cexact; sigdigits = 4)) pulls = repr(round.(pulls; digits = 2))
    @test all(agrees(P[g], Pexact[g]; nσ) for g in eachindex(P))
    @test all(agrees(c[i], cexact[i]; nσ) for i in eachindex(c))
    for head in (sampled.particles, sampled.slices)
        if size(head, 2) > 1
            centered = head .- sum(head; dims = 2) ./ size(head, 2)
            @test vanishes(centered)
        end
    end
    return pulls
end

const β, M, L, d = 3.0, 6, 3.0, 2
ring_trap(N, seed) = System(HarmonicTrap(1.0); N, M, β, L, dim = d, λ = 0.5, seed)
worm_set(mbar) = s -> (OpenClose(mbar; sector_weight = 0.2), AdvanceRecede(2), Swap(3), Reshape(3), Displace(0.5))

@testset "Head-to-tail distribution of $N bosons in a trap on a torus, m̄ = $mbar" for (N, mbar, seed) in
    ((1, 5, 11_000), (2, 5, 12_000), (3, 5, 13_000), (2, 3, 14_000))
    sampled = head_tail_sample(r -> ring_trap(N, seed + r), worm_set(mbar); mbar, L)
    compare("trap on a torus, N = $N, m̄ = $mbar", sampled, ring_trap_head_tail(β, M, L, d, N; mbar))
end

@testset "Head-to-tail distribution of $N bosons in a trap on a torus with worm_moves" for (N, seed) in
    ((1, 15_000), (3, 16_000))
    mbar = move_size(worm_moves(ring_trap(N, 0))[3])
    sampled = head_tail_sample(r -> ring_trap(N, seed + r), worm_moves; mbar, L, thermalisation = 20_000)
    compare("trap on a torus, worm_moves, N = $N, m̄ = $mbar", sampled, ring_trap_head_tail(β, M, L, d, N; mbar))
end

@testset "Head-to-tail distribution of $N free bosons on a torus, $name" for (N, name, seed) in
    ((3, "worm moves", 17_000), (3, "worm_moves", 18_000))
    β, M, L, λ = 1.0, 4, 2.5, 0.5
    build(r) = System(NoPotential(); N, M, β, L, λ, seed = seed + r)
    if name == "worm_moves"
        mbar = move_size(worm_moves(build(0))[3])
        sampled = head_tail_sample(build, worm_moves; mbar, L, thermalisation = 20_000)
    else
        mbar = M - 1
        moves = s -> (OpenClose(mbar; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))
        sampled = head_tail_sample(build, moves; mbar, L)
    end
    compare("free torus, $name, N = $N, m̄ = $mbar", sampled, free_head_tail(β, M, L, λ, d, N; mbar))
end
