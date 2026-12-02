# Shared driver for the scenario tests: thermalise with tuning, then measure with tuning frozen.
using PIMC

function sample!(s, moves, measurements; thermalisation = 20_000, steps = 300_000, every = 10)
    thermalise!(s, moves, thermalisation)
    run!(s, moves, steps, measurements; every)
    return measurements
end
