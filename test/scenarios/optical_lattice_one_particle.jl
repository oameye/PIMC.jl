# One particle in an optical lattice against the exact finite-M energy and density of the
# transfer matrix (test/helpers/transfer_matrix.jl), for the square lattice and for the ring
# lattice of field norm 25. The boxes hold whole unit cells (period √n along the axes). A link
# cannot reach half the box, erfc(L/(4√(λτ))) < 10⁻⁹ in every case, so only its nearest image
# contributes to the weight and to the kinetic energy.
using PIMC, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))
include(joinpath(@__DIR__, "..", "helpers", "transfer_matrix.jl"))
include(joinpath(@__DIR__, "..", "helpers", "action_transfer_matrix.jl"))
include(joinpath(@__DIR__, "..", "helpers", "replicas.jl"))

const λ = 1 / π^2
const CASES = (
    (name = "square lattice", V = OpticalLattice(-6.0, lattice_angles(1)), period = 1.0, L = 2.0, β = 1.0, M = 8, grid = 24, nbins = 8),
    (name = "square lattice, low temperature", V = OpticalLattice(-6.0, lattice_angles(1)), period = 1.0, L = 2.0, β = 3.0, M = 24, grid = 32, nbins = 8),
    (name = "ring lattice", V = OpticalLattice(-6.0, lattice_angles(25)), period = 5.0, L = 5.0, β = 1.0, M = 8, grid = 40, nbins = 10),
)

reference(c) = transfer_matrix(x -> PIMC.potential(c.V, x), c.L, λ, c.β / c.M, c.M; n = c.grid, dim = 2)
const EXACT = map(reference, CASES)

# Density histograms of independent chains, one per seed.
function replica_densities(c, build; replicas = 32, steps = 100_000)
    return map(1:replicas) do seed
        s = System(c.V; N = 1, c.M, c.β, c.L, λ, seed)
        (d,) = sample!(s, build(s), (Density(s; c.nbins),); thermalisation = 10_000, steps)
        reshape(distribution(d).mean, c.nbins, c.nbins)
    end
end

@testset "$(c.name): energy, $name moves" for (c, transfer) in zip(CASES, EXACT),
        (name, build) in (("canonical", canonical_moves), ("worm", worm_moves))
    s = System(c.V; N = 1, c.M, c.β, c.L, λ, seed = 41)
    (E,) = sample!(s, build(s), (ThermodynamicEnergy(s),); steps = 1_000_000)
    exact = transfer.energy
    @info "$(c.name), $name moves" exact energy = estimate(E)
    @test agrees(estimate(E), exact)
end

@testset "$(c.name): density" for (c, transfer) in zip(CASES[[1, 3]], EXACT[[1, 3]])
    exact = bin_average(transfer.density, c.nbins)
    samples = replica_densities(c, canonical_moves)
    @info "$(c.name) density" smallest_tail([a .- exact for a in samples])
    @test consistent([a .- exact for a in samples])
    # One number with more power than any single bin: the overlap ∫ n n_exact, which the
    # exact density gives as ∫ n_exact².
    @test consistent([[sum((a .- exact) .* exact)] for a in samples])

    # The lattice symmetries need no reference: translations by the period, the reflections
    # and the quarter turn map the density onto itself.
    cell = round(Int, c.nbins * c.period / c.L)
    symmetries = (
        "translation along x" => a -> circshift(a, (cell, 0)),
        "translation along y" => a -> circshift(a, (0, cell)),
        "reflection of x" => a -> reverse(a; dims = 1),
        "exchange of x and y" => permutedims,
        "quarter turn" => a -> reverse(permutedims(a); dims = 1),
    )
    for (label, g) in symmetries
        cell == c.nbins && startswith(label, "translation") && continue   # one cell: the identity
        @info "$(c.name) density, $label" smallest_tail([a .- g(a) for a in samples])
        @test consistent([a .- g(a) for a in samples])
    end
end

# The deep ring lattice at low temperature of docs/architecture/decisions/0053-canonical-moves-deep-lattice.md:
# V₀ = 10 and β = 5, at M = 20 with the primitive action. It tests that the moves leave the
# exact distribution stationary inside a deep well, not that they mix: neither move set
# carries the particle between the two sites of the cell within a run, so the density is not
# compared, and the energy is the same in both sites. At M = 20 the error per unit of run
# time is smaller than at M = 40, and the primitive transfer matrix is converged on the grid
# of 60 points, where the Takahashi-Imada one at M = 20 is not.
#
# Displace makes half of the attempts in both sets, which keep the default windows and gap:
# under the default weights it makes 1 in 21 or 41, and a defect of its acceptance shifts the
# energy by less than two errors. Beyond half of the attempts that shift grows no faster than
# the error at a fixed run time, since only Reshape relaxes the kinetic energy and every
# displacement evaluates all M beads
# (docs/architecture/decisions/0048-window-weight-half-the-beads.md). The chains of a set
# are independent and of equal length, so their mean has the error of the root sum of squares
# of their errors over their number, about 0.0043 in either set at 8 chains of 8·10⁵
# (canonical) and 1.2·10⁶ (worm) steps. Displace omitting bead M from its acceptance shifts
# the energy by 0.027 and 0.024, scaling its log ratio by 0.9 by 0.039 and 0.037, so the
# lengths put either shift at five errors or more.
const DEEP = (V = OpticalLattice(-10.0, lattice_angles(25)), L = 5.0, β = 5.0, M = 20)
const DEEP_EXACT = action_transfer_matrix(DEEP.V, Primitive(), DEEP.L, λ, DEEP.β / DEEP.M, DEEP.M; n = 60, dim = 2).energy
const DEEP_MOVES = (
    ("canonical", 800_000, () -> (Displace(1.0; weight = 2), Reshape(5), Permute(5))),
    ("worm", 1_200_000, () -> (Displace(1.0; weight = 4), Reshape(5), OpenClose(19), AdvanceRecede(5), Swap(5))),
)

@testset "Deep ring lattice, low temperature: energy, $name moves" for (name, steps, moves) in DEEP_MOVES
    (; V, L, β, M), exact = DEEP, DEEP_EXACT
    chains = map(1:8) do seed
        s = System(V; N = 1, M, β, L, λ, seed)
        (E,) = sample!(s, moves(), (ThermodynamicEnergy(s),); thermalisation = 20_000, steps, every = 20)
        estimate(E)
    end
    E = (sum(first, chains) / length(chains), sqrt(sum(c -> c.error^2, chains)) / length(chains))
    @info "Deep ring lattice, $name moves" exact energy = E
    @test agrees(E, exact)
end

# A heavy particle is classical: the ring polymer shrinks to a point with the Boltzmann weight
# exp(-βV), the density is exp(-βV)/∫exp(-βV) and the energy d/2β + ⟨V⟩. At λ = 10⁻⁵ the bead
# spread 2λβ(M² - 1)/12M² shifts the effective potential by less than 10⁻³, below the errors
# here. The grid of the transfer matrix cannot resolve links this short, so the quadrature of
# the Boltzmann weight is the reference.
@testset "Heavy particle in the lattice is classical" begin
    V, L, β, M, nbins = OpticalLattice(-3.0, lattice_angles(1)), 2.0, 1.0, 3, 8
    x = grid_axis(L, 96)
    v = [PIMC.potential(V, [a, b]) for a in x, b in x]
    w = exp.(-β .* v)
    energy = 1 / β + sum(v .* w) / sum(w)
    density = bin_average(w ./ (sum(w) * step(x)^2), nbins)

    moves(s) = (Displace(0.5), Reshape(2))
    s = System(V; N = 1, M, β, L, λ = 1.0e-5, seed = 42)
    (E,) = sample!(s, moves(s), (ThermodynamicEnergy(s),); steps = 1_000_000)
    @info "heavy particle" classical = energy energy = estimate(E)
    @test agrees(estimate(E), energy)

    samples = map(1:32) do seed
        s = System(V; N = 1, M, β, L, λ = 1.0e-5, seed)
        (d,) = sample!(s, moves(s), (Density(s; nbins),); thermalisation = 10_000, steps = 100_000)
        reshape(distribution(d).mean, nbins, nbins)
    end
    @test consistent([a .- density for a in samples])
    @test consistent([[sum((a .- density) .* density)] for a in samples])
end
