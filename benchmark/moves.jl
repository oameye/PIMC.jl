using BenchmarkTools: BenchmarkGroup, @benchmarkable

# Moves / <move> / <workload>: 1000 attempts of one move alone, started in the sector where it
# acts, on a thermalised workload. The cost per attempt is the time divided by 1000.
function benchmark_moves!(SUITE::BenchmarkGroup)
    for (name, build) in pairs(WORKLOADS)
        s, moves, _ = thermalised(build)
        for (i, move) in enumerate(moves)
            alone = (move,)
            home = home_sector(move)
            SUITE["Moves"][string(nameof(typeof(move)))][string(name)] =
                @benchmarkable measure!($s, $alone, (); steps = 1_000) setup = to_sector!($s, $moves, $home) seconds = 1
        end
    end
    return SUITE
end
