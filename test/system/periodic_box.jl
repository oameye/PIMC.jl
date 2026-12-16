# Wrapping into the periodic box [-L/2, L/2). `levy_bridge!` wraps every column of the bridge
# it is given, and the first column is not moved before that, so a two-column bridge returns
# the wrapped image of each coordinate of its first column.
using PathIntegralMonteCarlo, Random, Test

wrapped(x::Vector{Float64}, L::Float64) = PathIntegralMonteCarlo.levy_bridge!(Xoshiro(1), hcat(x, zeros(length(x))), L, 0.1, 0.5)[:, 1]

# Every float within `n` units in the last place of x.
function neighbours(x::Float64, n::Int)
    below = accumulate((y, _) -> prevfloat(y), 1:n; init = x)
    above = accumulate((y, _) -> nextfloat(y), 1:n; init = x)
    return vcat(below, x, above)
end

inbox(L) = c -> -L / 2 <= c < L / 2
# The same point of the torus: the displacement is a multiple of L up to rounding.
sametorus(x, y, L; tol) = all(i -> abs((y[i] - x[i]) / L - round((y[i] - x[i]) / L)) < tol, eachindex(x, y))

@testset "wrapping at the edge of the box, L = $L" for L in (3.0, 5.0, 10.0, 40.0, 2π, 0.1, 1.0e-3, 7.3e5)
    # the edges ±L/2 and their images, the cell boundaries and the origin
    x = reduce(vcat, (neighbours(k * L / 2, 4) for k in -9:9))
    y = wrapped(x, L)
    @test all(inbox(L), y)
    @test wrapped(y, L) == y   # wrapping is idempotent
    @test sametorus(x, y, L; tol = 1.0e-14)
    inside = filter(inbox(L), x)
    @test wrapped(inside, L) == inside   # a coordinate of the box is returned as it is
end

@testset "a wrapped coordinate is the same point of the torus, L = $L" for L in (3.0, 2π, 40.0)
    x = 20L .* (rand(Xoshiro(2), 10_000) .- 0.5)
    y = wrapped(x, L)
    @test all(inbox(L), y)
    @test sametorus(x, y, L; tol = 1.0e-12)
end

@testset "a coordinate too large to resolve the box is still mapped into it, L = $L" for L in (3.0, 4.0, 2π)
    @test all(inbox(L), wrapped([1.0e300, -1.0e300, floatmax(), -floatmax(), 2.0^60, -2.0^60 + 1], L))
    # finite floats of every magnitude: uniform bit patterns below the one of Inf
    x = rand(Xoshiro(3), (-1, 1), 10_000) .* reinterpret.(Float64, rand(Xoshiro(4), UInt64(0):(reinterpret(UInt64, Inf) - 1), 10_000))
    @test all(inbox(L), wrapped(x, L))
end
