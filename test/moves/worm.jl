# The worm algorithm's sector bookkeeping as seen through the public API: the initial sector,
# argument validation, which moves act in which sector, and that observables of closed
# configurations are measured in the Z sector only.
using PathIntegralMonteCarlo, Test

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

    # an overwhelming sector weight opens a worm at once and never closes it: Permute is then
    # skipped, Reshape acts on the windows away from the gap, Displace moves whole cycles, and
    # no measurement is taken
    s = trap_system(2; seed = 2)
    moves = (OpenClose(9; sector_weight = 1.0e90), Reshape(4), Displace(1.0), AdvanceRecede(3), Swap(4), Permute(4))
    measure!(s, (moves[1],), (); steps = 1)
    @test sector(s) == Sector.G
    E = ThermodynamicEnergy(s)
    measure!(s, moves, (E,); steps = 2_000, every = 1)
    @test sector(s) == Sector.G
    @test_throws ArgumentError estimate(E)
    @test attempts(moves[2]) > 0 && acceptance_rate(moves[2]) > 0
    @test attempts(moves[3]) > 0 && acceptance_rate(moves[3]) > 0 && attempts(moves[6]) == 0
    @test attempts(moves[4]) > 0 && attempts(moves[5]) > 0
    @test PathIntegralMonteCarlo.check_invariants(s)
    # Reshape alone moves beads and leaves the worm open
    before = copy(positions(s))
    measure!(s, (Reshape(4),), (); steps = 500)
    @test sector(s) == Sector.G && positions(s) != before
    @test PathIntegralMonteCarlo.check_invariants(s)

    # a run in which no selectable move acts in the current sector is rejected
    @test_throws ArgumentError measure!(s, (Permute(4),), (); steps = 10)
    @test_throws ArgumentError thermalise!(s, (Permute(4),); steps = 10)
    # Displace alone moves the open worldline's cycle and leaves the worm open
    before = copy(positions(s))
    measure!(s, (Displace(1.0),), (); steps = 200)
    @test sector(s) == Sector.G && positions(s) != before
    @test PathIntegralMonteCarlo.check_invariants(s)
    # a G-sector move alone is a valid kernel on the open worm
    n = attempts(moves[5])
    measure!(s, (moves[5],), (); steps = 100)
    @test attempts(moves[5]) == n + 100 && sector(s) == Sector.G
    # and in the Z sector, the G-sector moves alone are rejected
    z = trap_system(2; seed = 3)
    @test_throws ArgumentError measure!(z, (AdvanceRecede(3), Swap(4)), (); steps = 10)
end

@testset "to_sector! runs the chain into a sector; is_applicable says where a move acts" begin
    s = trap_system(2; seed = 9)
    moves = (OpenClose(4; sector_weight = 0.3), AdvanceRecede(3), Swap(4), Reshape(4), Displace(1.0), Permute(4))
    @test to_sector!(s, moves, Sector.Z) === nothing
    @test sector(s) == Sector.Z
    for target in (Sector.G, Sector.Z, Sector.G)
        to_sector!(s, moves, target)
        @test sector(s) == target
        @test PathIntegralMonteCarlo.check_invariants(s)
    end
    # nothing is drawn when the system is already there
    before, n = copy(positions(s)), sum(attempts, moves)
    to_sector!(s, moves, Sector.G)
    @test positions(s) == before && sum(attempts, moves) == n
    # without OpenClose the sector cannot change, and a budget of moves can run out
    @test_throws ArgumentError to_sector!(s, (Reshape(4), Displace(1.0)), Sector.Z)
    @test_throws ErrorException to_sector!(s, moves, Sector.Z; max_steps = 0)
    @test_throws ArgumentError to_sector!(s, moves, Sector.Z; max_steps = -1)

    @test all(PathIntegralMonteCarlo.is_applicable(m, sec) for m in (Displace(1.0), Reshape(4), OpenClose(4)) for sec in (Sector.Z, Sector.G))
    @test PathIntegralMonteCarlo.is_applicable(Permute(4), Sector.Z) && !PathIntegralMonteCarlo.is_applicable(Permute(4), Sector.G)
    @test all(PathIntegralMonteCarlo.is_applicable(m, Sector.G) && !PathIntegralMonteCarlo.is_applicable(m, Sector.Z) for m in (AdvanceRecede(3), Swap(4)))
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
# differ only in their seed agree on it, and the G sector then takes the targeted share. The
# failure this guards against leaves weights orders of magnitude apart; the median of a
# settled tuning lies within a few grid steps of 1.25 of the others.
within_tenfold(weights) = all(w -> 0.1 < w / sort(weights)[cld(length(weights), 2)] < 10, weights)

@testset "The tuned sector weight is reproducible across seeds" begin
    build(seed) = System(HarmonicTrap(1.0), HarmonicInteraction(0.5); N = 4, M = 16, β = 4.0, L = 40.0, seed)
    weights = map(1:12) do seed
        s = build(seed)
        moves = worm_moves(s)
        thermalise!(s, moves; steps = 60_000)
        sector_weight(moves[3])
    end
    @test within_tenfold(weights)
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

# Two bosons whose worm can stay open for a large part of a short thermalisation. Every seed
# must leave a weight near the others, and the chain whose weight lies farthest from the
# median must still close its worm. That tuned chains sample the exact exchange of this
# system is tested over 100 seeds in test/observables/calibration.jl.
@testset "A short thermalisation leaves a usable sector weight on every seed" begin
    β, M, κ = 1.0, 10, 2.0
    build(seed) = System(HarmonicTrap(1.0), HarmonicInteraction(κ); N = 2, M, β, L = 200.0, dim = 2, λ = 0.5, seed, initial_extent = 2.0)
    seeds = 1001:1400
    weights = map(seeds) do seed
        s = build(seed)
        moves = worm_moves(s)
        thermalise!(s, moves; steps = 20_000)
        sector_weight(moves[3])
    end
    @test within_tenfold(weights)
    median = sort(weights)[cld(length(weights), 2)]
    worst = seeds[argmax(abs.(log.(weights ./ median)))]
    s = build(worst)
    moves = worm_moves(s)
    thermalise!(s, moves; steps = 20_000)
    measure!(s, moves, (); steps = 20_000)
    @test acceptance_rate(moves[3]) > 0.1
end

# Thermalising in pieces is the same chain as one call of the same length: each call resumes
# the tuning where the last one stopped, so the weight, the step sizes and the configuration
# agree exactly, also from a first weight far from the tuned one.
@testset "Thermalisation in pieces equals one call" begin
    for w0 in (1.0, 1.0e8)
        runs = map(((1, 200_000), (200, 1_000))) do (calls, steps)
            s = trap_system(1; seed = 6)
            moves = (OpenClose(4; sector_weight = w0), AdvanceRecede(3), Reshape(5))
            for _ in 1:calls
                thermalise!(s, moves; steps)
            end
            (sector_weight(moves[1]), move_size(moves[3]), copy(positions(s)))
        end
        @test runs[1] == runs[2]
        @test 1.0e-2 < runs[1][1] < 1.0e2
    end
    build() = System(HarmonicTrap(1.0), HarmonicInteraction(0.5); N = 4, M = 16, β = 4.0, L = 40.0, seed = 3)
    runs = map(((1, 60_000), (60, 1_000))) do (calls, steps)
        s = build()
        moves = worm_moves(s)
        for _ in 1:calls
            thermalise!(s, moves; steps)
        end
        (map(move_size, moves), sector_weight(moves[3]), copy(positions(s)))
    end
    @test runs[1] == runs[2]
end

# A first weight twelve orders of magnitude off is not a tuned weight before the tuning has
# gone through its cycles between the sectors: measure! says so instead of starting, and a
# further thermalise! continues.
@testset "measure! refuses a sector weight that did not settle" begin
    s = trap_system(1; seed = 5)
    moves = (OpenClose(4; sector_weight = 1.0e12), AdvanceRecede(3), Reshape(5))
    thermalise!(s, moves; steps = 300)
    @test sector_weight(moves[1]) < 1.0e12
    @test_throws ArgumentError measure!(s, moves, (); steps = 10)
    thermalise!(s, moves; steps = 600_000)
    measure!(s, moves, (); steps = 10)
    @test 1.0e-2 < sector_weight(moves[1]) < 1.0e2
    # a move that was never tuned keeps its weight and is not refused
    fresh = (OpenClose(4; sector_weight = 1.0e12), AdvanceRecede(3), Reshape(5))
    measure!(trap_system(1; seed = 5), fresh, (); steps = 10)
    @test sector_weight(fresh[1]) == 1.0e12
end

# The message says what to do, and following it works: a move built with the first weight it
# suggests settles in a thermalisation of the length that the message asks for.
@testset "The unsettled-weight error names a weight that settles" begin
    s = trap_system(1; seed = 6)
    moves = (OpenClose(4; sector_weight = 1.0e4), AdvanceRecede(3), Reshape(5))
    thermalise!(s, moves; steps = 300)
    err = try
        measure!(s, moves, (); steps = 10)
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("thermalise!", err.msg)
    found = match(r"first sector_weight near ([0-9.eE+-]+),", err.msg)
    @test found !== nothing
    suggested = parse(Float64, found[1])
    @test suggested < 1.0e4
    s = trap_system(1; seed = 6)
    moves = (OpenClose(4; sector_weight = suggested), AdvanceRecede(3), Reshape(5))
    thermalise!(s, moves; steps = 20_000)
    measure!(s, moves, (); steps = 10)
    @test 1.0e-2 < sector_weight(moves[1]) < 1.0e2
end

# Two bosons with a stiff pair interaction close their worm rarely: a stay in a sector lasts
# tens of tuning windows, and a tuning that follows the stays never settles. The sector
# weight settles within a million thermalisation steps on every seed, and the G sector then
# takes about its target share of the time.
@testset "The sector weight settles when the stays in a sector last many windows" begin
    build(seed) = System(HarmonicTrap(1.0), HarmonicInteraction(2000.0); N = 2, M = 10, β = 1.0, L = 200.0, dim = 2, λ = 0.5, seed, initial_extent = 2.0)
    shares = map(1:8) do seed
        s = build(seed)
        moves = worm_moves(s)
        for _ in 1:20
            thermalise!(s, moves; steps = 50_000)
            try
                measure!(s, moves, (); steps = 1)
                break
            catch e
                e isa ArgumentError || rethrow()
            end
        end
        open = 0
        for _ in 1:20_000
            measure!(s, moves, (); steps = 10)
            open += sector(s) == Sector.G
        end
        open / 20_000
    end
    @test 0.35 < sum(shares) / length(shares) < 0.65
end

# The open worm owns its largest gap: a worm opened with gaps up to 9 is closed with that
# limit by an OpenClose of a smaller one, whatever its gap.
@testset "Closing uses the largest gap recorded on the worm" begin
    for seed in 1:20
        s = trap_system(1; seed)
        measure!(s, (OpenClose(9; sector_weight = 1.0e90),), (); steps = 1)
        @test sector(s) == Sector.G
        measure!(s, (OpenClose(2; sector_weight = 1.0e-90),), (); steps = 1)
        @test sector(s) == Sector.Z
        @test PathIntegralMonteCarlo.check_invariants(s)
    end
end

@testset "worm_head, worm_tail and worm_gap read the open worldline" begin
    s = trap_system(3; seed = 5)
    @test worm_gap(s) == 0
    @test_throws ArgumentError worm_head(s)
    @test_throws ArgumentError worm_tail(s)
    mbar, M = 6, nslices(s)
    moves = (OpenClose(mbar; sector_weight = 0.3), AdvanceRecede(3), Swap(4), Reshape(4), Displace(1.0))
    opened, wrapped, consistent = 0, 0, true
    for _ in 1:4_000
        measure!(s, moves, (); steps = 5)
        if sector(s) == Sector.Z
            consistent &= worm_gap(s) == 0
            continue
        end
        opened += 1
        h, t, g = worm_head(s), worm_tail(s), worm_gap(s)
        consistent &= 1 <= g <= mbar && t.slice == mod1(h.slice + g, M)
        # the tail is on the head's particle unless the gap passes slice M
        if h.slice + g <= M
            consistent &= t.particle == h.particle
        else
            wrapped += 1
            consistent &= 1 <= t.particle <= nparticles(s)
        end
    end
    @test consistent
    @test opened > 0 && wrapped > 0
    # an overwhelming sector weight opens the worm: the readers are inferred
    measure!(s, (OpenClose(mbar; sector_weight = 1.0e90),), (); steps = 1)
    @test sector(s) == Sector.G
    @test (@inferred worm_head(s)) isa @NamedTuple{particle::Int, slice::Int}
    @test (@inferred worm_tail(s)) isa @NamedTuple{particle::Int, slice::Int}
    @test (@inferred worm_gap(s)) isa Int
end

@testset "Configurations stay consistent across sector changes" begin
    s = System(HarmonicTrap(1.0), HarmonicInteraction(1.0); N = 3, M = 12, β = 1.0, L = 40.0, seed = 4, initial_extent = 2.0)
    moves = (Reshape(4), Displace(1.0), Permute(4), OpenClose(11; sector_weight = 0.3), AdvanceRecede(3), Swap(4))
    thermalise!(s, moves; steps = 5_000)
    for _ in 1:200
        measure!(s, moves, (); steps = 50)
        @test PathIntegralMonteCarlo.check_invariants(s)
    end
    @test all(>(0), map(attempts, moves))
end
