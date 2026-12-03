using BenchmarkTools: BenchmarkGroup, @benchmarkable

# Moves / <move> / <workload>: 1000 attempts of one move alone, started in the sector where it
# acts, on a thermalised workload. The cost per attempt is the time divided by 1000. Every
# sample starts from a copy of the same configuration, moves and generator, so it runs the
# same trajectory and the minimum time is a property of the code alone.
function benchmark_moves!(SUITE::BenchmarkGroup)
    for (name, build) in pairs(WORKLOADS)
        s, moves, _ = thermalised(build)
        for move in moves
            start = deepcopy(s)
            to_sector!(start, deepcopy(moves), lone_sector(move))
            alone = (move,)
            SUITE["Moves"][string(nameof(typeof(move)))][string(name)] =
                @benchmarkable measure!(x, mv, (); steps = 1_000) setup = (x = deepcopy($start); mv = deepcopy($alone)) evals = 1 seconds = 1
        end
    end
    return SUITE
end
