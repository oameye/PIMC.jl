# A short seeded run reproduces its recorded result. The sampled chain (bead
# positions and move attempts) must be bit-identical, so a pure refactor cannot change what
# is sampled. Estimators may be re-associated, so the energy is compared within 1000 ULP.
# Re-record (delete test/golden/ and run locally) only for an intended change of the physics
# or of the random-draw order, and say so in the commit.
using PIMC, StrictMode, Test
include(joinpath(@__DIR__, "..", "..", "workloads", "workloads.jl"))

const GOLDEN = joinpath(@__DIR__, "..", "golden")
const STEPS = 2_000
# Runs of STEPS steps after which a chain without two closed samples is declared stuck: ten
# times the worst case of a seed scan of both worm workloads (seeds 1 to 100,000 of
# worm_N4_M16 and 1 to 40,000 of worm_contact_N4_M12), where every seed had its two samples
# within the first run (at least 24).
const MAX_RUNS = 10

# The number of samples a run has taken. Samples are taken of closed configurations only,
# and a worm can stay open for longer than any fixed run, so the energy is not
# known to exist after a given number of steps.
mutable struct Samples
    n::Int
end
PIMC.observe!(c::Samples, ::System) = (c.n += 1; nothing)

# `label` names the recorded files of the run of `build` with `seed`.
function golden_run(label, build; seed)
    s, moves, _ = build(; seed)
    thermalise!(s, moves; steps = STEPS)
    energy = ThermodynamicEnergy(s)
    samples = Samples(0)
    measure!(s, moves, (energy, samples); steps = STEPS)
    # compared after a fixed number of steps, in whichever sector the chain is then
    chain = vcat(vec(positions(s)), map(Float64 ∘ attempts, collect(moves)))
    @test (@golden "$(label)_chain" chain dir = GOLDEN) == chain
    # the energy needs two samples: a chain that was open for the whole run is continued,
    # deterministically, until it has them
    runs = 1
    while samples.n < 2
        runs < MAX_RUNS || error("$label: fewer than two closed configurations in $(runs * STEPS) steps")
        measure!(s, moves, (energy, samples); steps = STEPS)
        runs += 1
    end
    E = first(estimate(energy))
    @test (@golden "$(label)_energy" E dir = GOLDEN ulps = 1000) == E
    return nothing
end

@testset "golden $name" for (name, build) in pairs(WORKLOADS)
    golden_run(name, build; seed = 42)
end

# The latest first sample of the seed scan above: when recorded, the worm of this seed was open
# at every scheduled sample of the first 1,690 of the 2,000 measured steps, so the chain is
# compared after a run spent mostly in the G sector. The continuation is not reached here.
@testset "golden worm_N4_M16, worm open for most of the run" begin
    golden_run("worm_N4_M16_late", worm_N4_M16; seed = 87135)
end
