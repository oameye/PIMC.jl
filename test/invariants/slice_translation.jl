# Imaginary-time translation invariance: the weight of a closed configuration does not single
# out a time slice, so the average of any quantity that lives on one slice or one link is the
# same for every slice. A sampler can break this where the storage does single one out: at
# the wrap from bead M to bead 1, at the ends of a move's window, at the head and tail of a
# worm. The test finds a bias localised on slices; a bias that is the same on every slice is
# invisible to it and is the business of the exact finite-M energies in test/scenarios.
using PathIntegralMonteCarlo, Random, Test
using PathIntegralMonteCarlo: check_invariants, observe!, potential, prepare_interaction
include(joinpath(@__DIR__, "..", "helpers", "replicas.jl"))

# Sums per slice of the external potential and of the squared pair distance, and per link of
# the squared link length. Link j < M joins beads j and j + 1 of one particle; link M closes
# the worldline from bead M of particle p to bead 1 of particle `permutation(s)[p]`, which is
# another particle under exchange.
mutable struct SliceSums{P}
    const potential::P
    const V::Vector{Float64}
    const pair::Vector{Float64}
    const link::Vector{Float64}
    samples::Int
end
function SliceSums(V, s::System)
    M = nslices(s)
    return SliceSums(V, zeros(M), zeros(M), zeros(M), 0)
end

function PathIntegralMonteCarlo.observe!(o::SliceSums, s::System)
    x, P = positions(s), permutation(s)
    dim, M, N = size(x)
    for j in 1:M, p in 1:N
        o.V[j] += potential(o.potential, view(x, :, j, p))
        for q in (p + 1):N
            o.pair[j] += sum(abs2(x[d, j, p] - x[d, j, q]) for d in 1:dim)
        end
        j′, p′ = j < M ? (j + 1, p) : (1, P[p])
        o.link[j] += sum(abs2(x[d, j′, p′] - x[d, j, p]) for d in 1:dim)
    end
    o.samples += 1
    return nothing
end

# The per-slice averages of independent chains, one replica matrix per quantity.
function slice_replicas(build, moves, seeds; steps)
    runs = map(seeds) do seed
        V, s = build(seed)
        set = moves(s)
        o = SliceSums(V, s)
        thermalise!(s, set; steps = 10_000)
        measure!(s, set, (o,); steps, every = 10)
        o.samples > steps ÷ 100 || error("the chain of seed $seed took $(o.samples) samples in $steps steps")
        o
    end
    return (; (name => replicas(i -> getfield(runs[i], name) ./ runs[i].samples, eachindex(runs)) for name in (:V, :pair, :link))...)
end

const β, M = 1.0, 12
# tabulated once for the time step and kinetic scale of every chain below
const contact = prepare_interaction(ContactInteraction(1.0; rmax = 3.0, ngrid = 60), 2, β / M, 0.5)
trap(N, interaction) = seed ->
(HarmonicTrap(1.0), System(HarmonicTrap(1.0), interaction; N, M, β, L = 200.0, seed))

# The steps keep a relative bias of 5.5 % on one slice, the excess of the links at bead 1 in the
# last test, at 8 errors or more in every quantity.
@testset "Slice averages do not depend on the slice: $name, $set moves" for
    (name, build, quantities, seeds, steps) in (
            ("one particle in the trap", trap(1, NoInteraction()), (:V, :link), 1:48, 25_000),
            ("three bosons with a harmonic pair interaction", trap(3, HarmonicInteraction(0.5)), (:V, :pair, :link), 101:148, 15_000),
            ("three bosons with a contact interaction", trap(3, contact), (:V, :pair, :link), 201:248, 20_000),
        ),
        (set, moves) in (("canonical", canonical_moves), ("worm", worm_moves))

    sums = slice_replicas(build, moves, seeds; steps)
    for quantity in quantities
        x = getfield(sums, quantity)
        @info "slice translation: $name, $set moves" quantity largest_contrast = largest_contrast(x) resolution = resolution(x)
        @test uniform(x)
    end
end

# The power of the test, on a free particle, whose links have no potential to hide behind.
# Between the moves of the package, bead 1 is redrawn from its conditional distribution given
# its two neighbours: a Gaussian about their midpoint with variance λτ per coordinate, which
# is a valid heat-bath update. Drawn with a variance that is too large it is the kind of
# error the thesis suspected in its advance and recede updates (arXiv:2406.03959, Sec. 5.2.2),
# confined to one slice. The correct update must pass and the wrong one must be found, at 10
# errors.
function kicked_links(seed, variance_factor; steps = 800, M = 16, λ = 0.5, β = 1.0)
    s = System(NoPotential(); N = 1, M, β, L = 1.0e4, λ, seed, initial_extent = 1.0)
    x, moves, rng = parent(positions(s)), (Reshape(4),), Xoshiro(seed)
    o = SliceSums(NoPotential(), s)
    thermalise!(s, moves; steps = 2_000)
    for _ in 1:steps
        measure!(s, moves, (); steps = 10)
        for d in axes(x, 1)
            x[d, 1, 1] = (x[d, M, 1] + x[d, 2, 1]) / 2 + sqrt(variance_factor * λ * timestep(s)) * randn(rng)
        end
        observe!(o, s)
    end
    check_invariants(s)
    maximum(abs, x) < 2.5e3 || error("the path has left the region where the box plays no role")
    return o.link ./ o.samples
end

@testset "A bias on one slice is found" begin
    seeds = 301:348
    # mean length of the two links at bead 1 over that of the other links, minus one
    excess(x) = (sum(x[:, [1, end]]) / 2) / (sum(x[:, 2:(end - 1)]) / (size(x, 2) - 2)) - 1
    correct = replicas(seed -> kicked_links(seed, 1.0), seeds)
    @test uniform(correct)
    wrong = replicas(seed -> kicked_links(seed, 1.1), seeds)
    @info "slice translation, bead 1 redrawn with 1.1 times its variance" correct = largest_contrast(correct) wrong = largest_contrast(wrong) link_excess = excess(wrong)
    @test !uniform(wrong)
end
