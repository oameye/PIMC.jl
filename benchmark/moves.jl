using BenchmarkTools: BenchmarkGroup, @benchmarkable

# Moves / <move> / <workload>: 1000 attempts of one move alone, started in the sector where it
# acts, on a thermalised workload. The cost per attempt is the time divided by 1000.
function benchmark_moves!(SUITE::BenchmarkGroup)
    for (name, build) in pairs(WORKLOADS)
        s, moves, _ = thermalised(build)
        for (i, move) in enumerate(moves)
            weights = ntuple(k -> k == i ? 1.0 : 0.0, length(moves))
            home = home_sector(move)
            SUITE["Moves"][string(nameof(typeof(move)))][string(name)] =
                @benchmarkable run!($s, $moves, 1_000, (); weights = $weights) setup = to_sector!($s, $moves, $home) seconds = 1
        end
    end
    return SUITE
end
