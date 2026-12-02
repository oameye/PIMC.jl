# The worm algorithm's sector bookkeeping as seen through the public API: the initial sector,
# argument validation, which moves act in which sector, and that measurements are taken in
# the Z sector only.
using PIMC, Test

trap_system(N; seed) = System(HarmonicTrap(1.0); N, M = 10, β = 1.0, L = 100.0, seed, initial_extent = 2.0)

@testset "Worm moves validate their arguments" begin
    @test_throws ArgumentError OpenClose(0)
    @test_throws ArgumentError OpenClose(4; sector_weight = 0.0)
    @test_throws ArgumentError OpenClose(4; sector_weight = Inf)
    @test_throws ArgumentError AdvanceRecede(0)
    @test_throws ArgumentError Swap(0)
    @test move_size(OpenClose(4)) == 4
    @test move_size(AdvanceRecede(3)) == 3
    @test move_size(Swap(5)) == 5
    @test sector_weight(OpenClose(4; sector_weight = 0.25)) == 0.25
    s = System(HarmonicTrap(1.0); N = 1, M = 10, β = 1.0, L = 100.0, seed = 1)
    @test_throws ArgumentError measure!(s, (OpenClose(4), OpenClose(5)), (); steps = 10)
    @test_throws ArgumentError thermalise!(s, (OpenClose(4), Reshape(3), OpenClose(4)); steps = 10)
end

@testset "Sectors: who acts where" begin
    s = trap_system(2; seed = 1)
    @test sector(s) == Sector.Z
    # without OpenClose the worm never opens, so the G-sector moves never act
    moves = (Reshape(4), AdvanceRecede(3), Swap(4))
    measure!(s, moves, (); steps = 1_000)
    @test sector(s) == Sector.Z
    @test attempts(moves[1]) > 0 && attempts(moves[2]) == 0 && attempts(moves[3]) == 0

    # an overwhelming sector weight opens a worm at once and never closes it: Displace is
    # then skipped, Reshape acts on the windows away from the gap and no measurement is taken
    s = trap_system(2; seed = 2)
    moves = (OpenClose(9; sector_weight = 1.0e90), Reshape(4), Displace(1.0), AdvanceRecede(3), Swap(4))
    measure!(s, (moves[1],), (); steps = 1)
    @test sector(s) == Sector.G
    E = ThermodynamicEnergy(s)
    measure!(s, moves, (E,); steps = 2_000, every = 1)
    @test sector(s) == Sector.G
    @test_throws ArgumentError estimate(E)
    @test attempts(moves[2]) > 0 && acceptance_ratio(moves[2]) > 0 && attempts(moves[3]) == 0
    @test attempts(moves[4]) > 0 && attempts(moves[5]) > 0
    @test PIMC.check_invariants(s)
    # Reshape alone moves beads and leaves the worm open
    before = copy(positions(s))
    measure!(s, (Reshape(4),), (); steps = 500)
    @test sector(s) == Sector.G && positions(s) != before
    @test PIMC.check_invariants(s)

    # a run in which no selectable move acts in the current sector is rejected
    @test_throws ArgumentError measure!(s, (Permute(4), Displace(1.0)), (); steps = 10)
    @test_throws ArgumentError thermalise!(s, (Displace(1.0),); steps = 10)
    # a G-sector move alone is a valid kernel on the open worm
    n = attempts(moves[5])
    measure!(s, (moves[5],), (); steps = 100)
    @test attempts(moves[5]) == n + 100 && sector(s) == Sector.G
    # and in the Z sector, the G-sector moves alone are rejected
    z = trap_system(2; seed = 3)
    @test_throws ArgumentError measure!(z, (AdvanceRecede(3), Swap(4)), (); steps = 10)
end

@testset "Thermalisation tunes the sector weight; measurement freezes it" begin
    s = trap_system(1; seed = 3)
    moves = (OpenClose(9), AdvanceRecede(3), Reshape(5))
    thermalise!(s, moves; steps = 30_000)
    w = sector_weight(moves[1])
    @test w != 1.0
    measure!(s, moves, (); steps = 10_000)
    @test sector_weight(moves[1]) == w
end

# The weight that thermalisation leaves is the median over its tuning windows, so chains that
# differ only in their seed agree on it, and the G sector then takes the targeted share.
@testset "The tuned sector weight is reproducible across seeds" begin
    build(seed) = System(HarmonicTrap(1.0), HarmonicPair(0.5); N = 4, M = 16, β = 4.0, L = 40.0, seed)
    weights = map(1:12) do seed
        s = build(seed)
        moves = worm_moves(s)
        thermalise!(s, moves; steps = 60_000)
        sector_weight(moves[3])
    end
    @test maximum(weights) < 3 * minimum(weights)
    s = build(13)
    moves = worm_moves(s)
    thermalise!(s, moves; steps = 60_000)
    open = 0
    for _ in 1:20_000
        measure!(s, moves, (); steps = 5)
        open += sector(s) == Sector.G
    end
    @test 0.25 < open / 20_000 < 0.75
end

@testset "Configurations stay consistent across sector changes" begin
    s = System(HarmonicTrap(1.0), HarmonicPair(1.0); N = 3, M = 12, β = 1.0, L = 40.0, seed = 4, initial_extent = 2.0)
    moves = (Reshape(4), Displace(1.0), Permute(4), OpenClose(11; sector_weight = 0.3), AdvanceRecede(3), Swap(4))
    thermalise!(s, moves; steps = 5_000)
    for _ in 1:200
        measure!(s, moves, (); steps = 50)
        @test PIMC.check_invariants(s)
    end
    @test all(>(0), map(attempts, moves))
end
