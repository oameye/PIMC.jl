# One particle in incoherent standing waves against the exact finite-M energy of the transfer
# matrix (test/helpers/transfer_matrix.jl), under both actions. In two dimensions the waves
# are the rational approximant 2/3 of the eightfold quasicrystal (docs/architecture/decisions/
# 0065-quasicrystal-in-a-rational-approximant.md), which repeats every 3 along both axes; in
# one dimension two waves of wave numbers π and 2π/3, a bichromatic lattice of period 3.
# Units of the quasicrystal: spacing a = 1 and λ = 1/π², so that the recoil energy π²λ/a² = 1.
#
# The time step is large, so that the two actions differ by many errors: 0.19 in two
# dimensions and 0.075 in one, against errors near 0.01. The grids are converged: the
# energies on 36 points per coordinate lie within 10⁻⁸ of those on 45 in two dimensions, and
# on 60 points within 10⁻¹¹ of those on 90 in one.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))
include(joinpath(@__DIR__, "..", "helpers", "transfer_matrix.jl"))

const λ = 1 / π^2
const CASES = (
    (
        name = "eightfold approximant 2/3", dim = 2, L = 3.0, grid = 36,
        V = StandingWaves([2.5 => [π, 0], 2.5 => [0, π], 2.5 => π * 2 / 3 .* [1, 1], 2.5 => π * 2 / 3 .* [1, -1]]),
    ),
    (name = "bichromatic line", dim = 1, L = 3.0, grid = 60, V = StandingWaves([3.0 => [π], 1.5 => [2π / 3]])),
)

@testset "$(c.name), $(nameof(typeof(action)))" for c in CASES, (action, seed) in ((Primitive(), 71), (TakahashiImada(), 72))
    β, M = 1.0, 4
    other = action isa Primitive ? TakahashiImada() : Primitive()
    exact = transfer_matrix(c.V, c.L, λ, β / M, M; n = c.grid, c.dim, action).energy
    wrong = transfer_matrix(c.V, c.L, λ, β / M, M; n = c.grid, c.dim, action = other).energy
    s = System(c.V; N = 1, M, β, c.L, λ, c.dim, action, seed)
    (E,) = sample!(s, canonical_moves(s), (ThermodynamicEnergy(s),); steps = 1_000_000)
    @info "$(c.name), one particle" action exact other = wrong energy = estimate(E)
    @test agrees(estimate(E), exact)
    @test !agrees(estimate(E), wrong)
end
