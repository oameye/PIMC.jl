# Shared driver for the scenario tests: thermalise with tuning, then measure with tuning frozen.
using PathIntegralMonteCarlo

function sample!(s, moves, measurements; thermalisation = 20_000, steps = 300_000, every = 10)
    thermalise!(s, moves; steps = thermalisation)
    measure!(s, moves, measurements; steps, every)
    return measurements
end
