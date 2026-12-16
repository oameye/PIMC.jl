# The free propagator of the torus, ln Πₐ Σₙ exp(-(Δₐ + nL)²/4λt), against the image sum in
# BigFloat: over the whole minimum-image cell, from a box many link lengths wide, where the
# other images are skipped, to one that a link crosses many times over, and across the
# crossover where they start to be evaluated (§3 of the derivations).
using PathIntegralMonteCarlo, Test

setprecision(BigFloat, 256)

# ln Σₙ exp(-c (Δ + nL)²) with every image of relative weight above e⁻²⁰⁰, for |Δ| up to 4L.
function exact_log_image_sum(Δ::Float64, L::Float64, c::Float64)
    Δb, Lb, cb = big(Δ), big(L), big(c)
    nmax = ceil(Int, sqrt(200 / (cb * Lb^2))) + 8
    return log(sum(exp(-cb * (Δb + n * Lb)^2) for n in -nmax:nmax))
end

const L, λ = 2.0, 0.5
# cL² from the smallest box `System` admits over a segment of β, 40/64², to a box whose other images
# vanish everywhere but within 2·10⁻³ L of the cell boundary
const SPREADS = (0.01, 0.02, 0.05, 0.1, 0.3, 1.0, π, 5.0, 10.0, 20.0, 39.0, 40.0, 41.0, 80.0, 160.0, 400.0, 1.0e3, 1.0e4)

# The coordinate differences of one cell: a grid with the edges, and the differences around
# cL(L - 2|Δ|) = 40, where the other images start to be evaluated.
function differences(c::Float64)
    crossover = filter(Δ -> abs(Δ) <= L / 2, [L / 2 - E / (2c * L) for E in 30:0.5:50])
    return vcat(range(-L / 2, L / 2; length = 401), crossover, -crossover, prevfloat(L / 2), nextfloat(-L / 2))
end

relative_error(got, exact) = Float64(abs(got - exact) / max(1, abs(exact)))

@testset "one coordinate agrees with the BigFloat image sum, cL² = $a" for a in SPREADS
    c = a / L^2
    t = 1 / (4λ * c)
    worst = maximum(differences(c)) do Δ
        relative_error(PathIntegralMonteCarlo.torus_log_propagator([Δ], [0.0], L, λ, t), exact_log_image_sum(Δ, L, c))
    end
    @test worst <= 8eps()
end

@testset "three coordinates agree with the BigFloat image sum, cL² = $a" for a in SPREADS
    c = a / L^2
    t = 1 / (4λ * c)
    Δs = differences(c)
    worst = 0.0
    for (i, Δ) in enumerate(Δs)
        # the points need not be minimum images of each other
        x = [Δ + 3L, Δs[mod1(7i, length(Δs))], Δs[mod1(13i + 5, length(Δs))] - L]
        y = [0.0, 0.0, 0.0]
        exact = sum(exact_log_image_sum(x[d], L, c) for d in 1:3)
        worst = max(worst, relative_error(PathIntegralMonteCarlo.torus_log_propagator(x, y, L, λ, t), exact))
    end
    @test worst <= 16eps()
end

# Every image sum of a system spans a segment of at most β: the windows and worm gaps of the
# moves span at most M - 1 links, and the closed loop that starts each worldline spans M. A
# box that `System` admits must therefore have the complete image sum over every segment
# from one link to β. The boxes run from far below the smallest one admitted to well above,
# in steps of 2 %.
@testset "every box System admits sums all images over segments up to β" begin
    β, M = 1.0, 4
    τ = β / M
    admitted = 0
    worst = 0.0
    for L in 0.05 * 1.02 .^ (0:90)
        admits = try
            System(NoPotential(); N = 1, M = M, β = β, L = L, dim = 1, λ = λ, seed = 1)
            true
        catch e
            e isa ArgumentError || rethrow()
            false
        end
        admits || continue
        admitted += 1
        for m in 1:M
            t = m * τ
            c = 1 / (4λ * t)
            for Δ in range(-L / 2, L / 2; length = 41)
                exact = exact_log_image_sum(Δ, L, c)
                worst = max(worst, relative_error(PathIntegralMonteCarlo.torus_log_propagator([Δ], [0.0], L, λ, t), exact))
            end
        end
    end
    @test 0 < admitted < 91
    @test worst <= 8eps()
end
