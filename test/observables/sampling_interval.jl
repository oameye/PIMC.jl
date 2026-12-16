# The default spacing of the samples of `measure!`: `sampling_interval(s)`, which
# `thermalise!` sets from the autocorrelation time of the energy (ADR 0079).
using PathIntegralMonteCarlo, Test

@testset "measure! samples every sampling_interval(s) steps by default" begin
    s = System(HarmonicTrap(1.0); N = 2, M = 16, β = 2.0, L = 50.0, dim = 2, seed = 1, initial_extent = 2.0)
    moves = canonical_moves(s)
    k = sampling_interval(s)
    @test k >= 1
    E = ThermodynamicEnergy(s)
    measure!(s, moves, (E,); steps = 10_000)
    @test sample_count(E) == 10_000 ÷ k
    measure!(s, moves, (E,); steps = 10_000, every = 7)
    @test sample_count(E) == 10_000 ÷ k + 10_000 ÷ 7
end

# Few closed configurations in the second half leave the interval as it was; enough of them
# set it from the energy, and the chain is the same as without the probe because observing
# draws no random number: two systems of one seed thermalised for different lengths agree up
# to the shorter length, which a probe drawing numbers would break.
@testset "thermalise! sets the interval and leaves the chain alone" begin
    build() = System(HarmonicTrap(1.0); N = 2, M = 32, β = 4.0, L = 50.0, dim = 2, seed = 3, initial_extent = 2.0)
    s = build()
    moves = canonical_moves(s)
    before = sampling_interval(s)
    thermalise!(s, moves; steps = 100)
    @test sampling_interval(s) == before
    thermalise!(s, moves; steps = 400_000)
    @test sampling_interval(s) != before
    @test sampling_interval(s) >= 1

    a, b = build(), build()
    ma, mb = canonical_moves(a), canonical_moves(b)
    thermalise!(a, ma; steps = 1_000)
    thermalise!(b, mb; steps = 500)
    thermalise!(b, mb; steps = 500)
    @test positions(a) == positions(b)
end
