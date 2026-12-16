# Symmetries of the Hamiltonian that the sampled distribution must share: rotation about the
# centre of an isotropic trap, translation on a torus without a potential, and exchange of
# particle labels. None needs an exact solution, and each fails for a move that prefers a
# direction, a place in the box or a label.
using PathIntegralMonteCarlo, Test
using PathIntegralMonteCarlo: observe!, potential
include(joinpath(@__DIR__, "..", "helpers", "replicas.jl"))

# Sums over beads of functions that average to zero under the symmetry in question.
struct ZeroModes{F}
    modes::F                   # bead position -> tuple of numbers with zero expectation
    sums::Vector{Float64}
end
ZeroModes(modes, n::Int) = ZeroModes(modes, zeros(n))

function PathIntegralMonteCarlo.observe!(o::ZeroModes, s::System)
    x = positions(s)
    for p in axes(x, 3), j in axes(x, 2)
        o.sums .+= o.modes(view(x, :, j, p))
    end
    return nothing
end

# Per particle label, the sum over its beads of |x|² and of the external potential.
struct LabelSums{P}
    potential::P
    x2::Vector{Float64}
    V::Vector{Float64}
end

function PathIntegralMonteCarlo.observe!(o::LabelSums, s::System)
    x = positions(s)
    for p in axes(x, 3), j in axes(x, 2)
        o.x2[p] += sum(abs2, view(x, :, j, p))
        o.V[p] += potential(o.potential, view(x, :, j, p))
    end
    return nothing
end

function run!(s, moves, observables; steps = 120_000)
    thermalise!(s, moves; steps = 20_000)
    measure!(s, moves, observables; steps, every = 20)
    return observables
end

sets = (("canonical", canonical_moves), ("worm", worm_moves))

# Angular harmonics cos kφ and sin kφ of the bead positions, bare and weighted by |x|², for
# k = 1..4. The weighted second harmonic is x² - y² and 2xy, so it also says that the cloud
# is as wide along x as along y and that the axes are uncorrelated.
function harmonics(x)
    r2 = x[1]^2 + x[2]^2
    u = complex(x[1], x[2]) / sqrt(r2)
    c = (u, u^2, u^3, u^4)
    return map(real, c)..., map(imag, c)..., map(z -> r2 * real(z), c)..., map(z -> r2 * imag(z), c)...
end

# The symmetries of the square grid of a Density, as moments of the histogram that vanish
# for a rotation-invariant cloud: left against right, bottom against top, the two diagonals,
# and x against y.
function grid_asymmetries(d::Density)
    axis, n = distribution(d)
    n = reshape(n, length(axis), length(axis))
    total = sum(n)
    return (
        sum(n[i, j] * sign(axis[i]) for i in eachindex(axis), j in eachindex(axis)) / total,
        sum(n[i, j] * sign(axis[j]) for i in eachindex(axis), j in eachindex(axis)) / total,
        sum(n[i, j] * sign(axis[i]) * sign(axis[j]) for i in eachindex(axis), j in eachindex(axis)) / total,
        sum(n[i, j] * (abs(axis[i]) - abs(axis[j])) for i in eachindex(axis), j in eachindex(axis)) / total,
    )
end

# Three bosons with a harmonic pair interaction in the trap: the cloud is rotation invariant,
# and no particle label is preferred. The box is a few cloud sizes wide, for a grid that
# resolves the cloud.
@testset "The cloud in the trap is rotation invariant and its labels equivalent, $name moves" for (name, moves) in sets
    N, M, β, L = 3, 12, 1.0, 16.0
    V = HarmonicTrap(1.0)
    results = map(1:40) do seed
        s = System(V, HarmonicInteraction(0.5); N, M, β, L, seed)
        run!(s, moves(s), (ZeroModes(harmonics, 16), Density(s; nbins = 32), LabelSums(V, zeros(N), zeros(N))))
    end
    angular = replicas(i -> results[i][1].sums, eachindex(results))
    grid = replicas(i -> grid_asymmetries(results[i][2]), eachindex(results))
    x2 = replicas(i -> results[i][3].x2, eachindex(results))
    energy = replicas(i -> results[i][3].V, eachindex(results))
    @info "symmetries in the trap, $name moves" harmonics = largest_deviation(angular) grid = largest_deviation(grid) labels = largest_contrast(x2) label_resolution = resolution(x2)
    @test vanishes(angular)
    @test vanishes(grid)
    @test uniform(x2)
    @test uniform(energy)
end

# Plane waves of the box with a nonzero wave vector average to zero over a flat density.
function plane_waves(L)
    wave_vectors = ((1, 0), (0, 1), (1, 1), (1, -1), (2, 0), (0, 2), (2, 1), (1, 2))
    return x -> (
        (cos(2π * (n[1] * x[1] + n[2] * x[2]) / L) for n in wave_vectors)...,
        (sin(2π * (n[1] * x[1] + n[2] * x[2]) / L) for n in wave_vectors)...,
    )
end

# At 6·10⁴ steps a potential bump of 0.2 in the region x₁ > L/4 that Displace alone sees is found
# at 8 errors or more.
@testset "The density of free bosons on the torus is flat, $name moves" for (name, moves) in sets
    N, M, β, L, nbins = 3, 12, 1.0, 3.0, 6
    results = map(41:80) do seed
        s = System(NoPotential(); N, M, β, L, seed)
        run!(s, moves(s), (ZeroModes(plane_waves(L), 16), Density(s; nbins)); steps = 60_000)
    end
    waves = replicas(i -> results[i][1].sums, eachindex(results))
    bins = replicas(i -> distribution(results[i][2]).mean, eachindex(results))
    @info "flat density on the torus, $name moves" waves = largest_deviation(waves) bins = largest_deviation(bins, N / L^2)
    @test vanishes(waves)
    @test vanishes(bins, N / L^2)
end
