# One-body density matrix between shells (RegionDensityMatrix with `Shell`, docs/derivations.md
# §12.7) against its exact finite-M value for ideal bosons, the contract of the estimator, and
# its jackknife. Cells are tested in region_density_matrix_cells.jl.
#
# The system is one of test/observables/greens_function.jl, on which Close is bounded (§12.5),
# so the spread of independent replicas is an error bar.
using PathIntegralMonteCarlo, Test
using LinearAlgebra: tr
using PathIntegralMonteCarlo: observe!
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "worm_references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "region_matrix.jl"))

"""V(x) = -depth cos²(2πx/L): two wells, at 0 and L/2, on the ring of side L."""
struct DoubleWellRing <: PathIntegralMonteCarlo.AbstractPotential
    depth::Float64
    L::Float64
end
PathIntegralMonteCarlo.potential(V::DoubleWellRing, x::AbstractVector{Float64}) = -V.depth * cospi(2 * x[1] / V.L)^2
PathIntegralMonteCarlo.virial(V::DoubleWellRing, x::AbstractVector{Float64}) = x[1] * 2π * V.depth / V.L * sinpi(4 * x[1] / V.L)
PathIntegralMonteCarlo.check_dimension(::DoubleWellRing, dim::Int) = dim == 1 ? nothing : throw(ArgumentError("DoubleWellRing is one-dimensional"))

# The coherence between the two wells of a periodic potential, the analogue of two rings of a
# lattice, and a third region that is a shell around the first well: the off-diagonal elements
# take half the weight of each worm that joins two regions. The grid of the reference, 250
# midpoints, puts the boundaries of the regions between midpoints.
@testset "Shells: coherence between the wells of a periodic potential, N = $N" for (N, base) in ((1, 56_000), (3, 57_000))
    β, M, L, λ, depth = 1.0, 4, 2.5, 0.5, 2.0
    @test close_ratio_bound(; L, λ, τ = β / M, d = 1, sector_weight = 0.3, mbar = M - 1, vmax = depth) < 100
    # (centre, rmin, rmax) of each shell
    bounds = ((0.0, 0.0, 0.4), (L / 2, 0.0, 0.4), (0.0, 0.5, 0.6))
    shells = [Shell([c]; rmin, rmax) for (c, rmin, rmax) in bounds]
    function member(xi, a)
        c, rmin, rmax = bounds[a]
        return rmin <= abs(xi - L * round((xi - c) / L) - c) < rmax
    end
    build(seed) = System(DoubleWellRing(depth, L); N, M, β, L, λ, dim = 1, seed)
    moves(s) = (OpenClose(M - 1; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))
    x = region_replicas(build, moves, (s, mv) -> (RegionDensityMatrix(s, mv, shells),), seeds(base); steps = 1_000_000)
    exact = region_matrix_reference(
        y -> -depth * cospi(2y / L)^2, β, M, L, λ, N, 1, (y, dy) -> region_projector(member, y, dy, 3); n = 250
    )
    @info "coherence between the wells" exact = exact[1, 2] / sqrt(exact[1, 1] * exact[2, 2])
    compare_matrix("double well, N = $N", x, exact)
end

@testset "Contract of RegionDensityMatrix" begin
    s = System(NoPotential(); N = 2, M = 8, β = 1.0, L = 3.0, seed = 1)
    moves = (OpenClose(4; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))
    other = (OpenClose(4; sector_weight = 0.3), Reshape(2), Displace(1.0))
    @test_throws ArgumentError Cells(0)
    @test_throws ArgumentError Shell(Float64[]; rmax = 1.0)
    @test_throws ArgumentError Shell([0.0, 0.0]; rmin = 1.0, rmax = 1.0)
    @test_throws ArgumentError Shell([0.0, 0.0]; rmin = -0.1, rmax = 1.0)
    @test_throws ArgumentError Shell([NaN, 0.0]; rmax = 1.0)
    @test_throws ArgumentError Shell([Inf, 0.0]; rmax = 1.0)
    # a matrix holds at most 10⁶ points, and the grid is counted before its size overflows
    @test_throws ArgumentError RegionDensityMatrix(s, moves, Cells(38))
    @test_throws ArgumentError RegionDensityMatrix(s, moves, Cells(1371))
    @test_throws ArgumentError RegionDensityMatrix(s, moves, Cells(typemax(Int) ÷ 2))
    @test_throws ArgumentError RegionDensityMatrix(s, moves, Cells(2); regrowths = -1)
    # shells of the wrong dimension, beyond the minimum-image cell, or overlapping
    @test_throws ArgumentError RegionDensityMatrix(s, moves, [Shell([0.0]; rmax = 1.0)])
    @test_throws ArgumentError RegionDensityMatrix(s, moves, [Shell([0.0, 0.0]; rmax = 1.6)])
    @test_throws ArgumentError RegionDensityMatrix(s, moves, [Shell([0.0, 0.0]; rmax = 0.5), Shell([0.9, 0.0]; rmax = 0.5)])
    @test_throws ArgumentError RegionDensityMatrix(s, moves, [Shell([0.0, 0.0]; rmax = 0.5), Shell([0.0, 0.0]; rmin = 0.4, rmax = 0.8)])
    @test_throws ArgumentError RegionDensityMatrix(s, moves, Shell[])
    @test_throws ArgumentError RegionDensityMatrix(s, (Displace(1.0), Reshape(2)))
    # apart across the boundary of the box, and nested in the hole of another
    apart = [Shell([1.4, 0.0]; rmax = 0.5), Shell([-0.4, 0.0]; rmax = 0.5), Shell([1.4, 0.0]; rmin = 0.6, rmax = 0.7)]
    ρ, regions = RegionDensityMatrix(s, moves), RegionDensityMatrix(s, moves, apart)
    @test_throws ArgumentError distribution(ρ)
    @test_throws ArgumentError natural_orbital(ρ)
    @test_throws ArgumentError measure!(s, other, (ρ,); steps = 10)
    measure!(s, moves, (ρ, regions); steps = 20_000, every = 1)
    # the default grid holds at most 10⁴ points: 11 cells per axis in two dimensions
    d = distribution(ρ)
    @test keys(d) == (:axis, :mean, :error, :overlap)
    axis, mean, error = d
    @test axis == d.axis && mean == d.mean && error == d.error
    @test size(d.mean) == size(d.error) == (121, 121) && d.mean == d.mean' && length(d.axis) == 11
    @test d.axis ≈ range(-1.5 + 1.5 / 11; step = 3 / 11, length = 11)
    r = distribution(regions)
    @test keys(r) == (:axis, :mean, :error, :overlap)
    @test r.axis == apart && size(r.mean) == (3, 3)
    # the axis is a copy: changing it changes neither the estimator nor a later reading
    empty!(r.axis)
    @test distribution(regions).axis == apart
    o = natural_orbital(regions)
    @test length(o.orbital) == 3 && sum(abs2, o.orbital) ≈ 1 && sum(o.orbital) > 0
    @test o.fraction > 0 && o.error > 0
    line = System(NoPotential(); N = 2, M = 8, β = 1.0, L = 3.0, dim = 1, seed = 1)
    one = RegionDensityMatrix(line, moves)
    measure!(line, moves, (one,); steps = 2_000, every = 1)
    @test size(distribution(one).mean) == (140, 140)
    two = RegionDensityMatrix(line, moves, Cells(2))
    measure!(line, moves, (two,); steps = 20_000, every = 1)
    spectrum = occupations(two)
    leading = natural_orbital(two)
    @test length(spectrum.mean) == length(spectrum.error) == 2
    @test spectrum.mean ≈ sort(spectrum.mean; rev = true)
    @test spectrum.mean[1] ≈ leading.fraction && spectrum.error[1] ≈ leading.error
    # the eigenvalues sum to the jackknife of the trace, which differs from the trace of the
    # matrix of all samples by its bias correction, a fraction of the error
    @test sum(spectrum.mean) ≈ tr(distribution(two).mean) atol = minimum(spectrum.error)
    @test all(isfinite, spectrum.error) && all(>=(0), spectrum.error)
    c = coherence(two, 1, 2)
    @test isfinite(c.mean) && isfinite(c.error) && c.error >= 0
    @test coherence(two, 1, 1) == (; mean = 1.0, error = 0.0)
    @test_throws ArgumentError coherence(two, 0, 1)
end

# When every closed sample with particles lies in one block, leaving that block out leaves no
# normalisation: the jackknife of the fraction throws instead of returning a number.
@testset "natural_orbital with the normalisation in one block" begin
    s = System(NoPotential(); N = 2, M = 8, β = 1.0, L = 3.0, dim = 1, seed = 1, ensemble = GrandCanonical(0.0; capacity = 4))
    vacuum = System(NoPotential(); N = 0, M = 8, β = 1.0, L = 3.0, dim = 1, seed = 1, ensemble = GrandCanonical(0.0; capacity = 4))
    moves = (OpenClose(4; sector_weight = 0.3), AdvanceRecede(2), Swap(2), Reshape(2), Displace(1.0))
    ρ = RegionDensityMatrix(s, moves, Cells(3))
    observe!(ρ, s)
    foreach(_ -> observe!(ρ, vacuum), 1:9)
    @test size(distribution(ρ).mean) == (3, 3)
    @test_throws ArgumentError natural_orbital(ρ)
end
