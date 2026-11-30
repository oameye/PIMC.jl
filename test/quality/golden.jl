# Gate 7: a short seeded run is bit-identical to its recorded result, so a pure refactor
# cannot change the sampled chain. Re-record (delete test/golden/ and run locally) only for an
# intended change of the random-draw order or of the physics, and say so in the commit.
# Run: julia --project=test/strict test/quality/golden.jl
using PIMC, StrictMode, Test
include(joinpath(@__DIR__, "..", "..", "workloads", "workloads.jl"))

const GOLDEN = joinpath(@__DIR__, "..", "golden")

@testset "golden $name" for (name, build) in pairs(WORKLOADS)
    s, moves, measurements = build(; seed = 42)
    thermalise!(s, moves, 2_000)
    energy = Energy()
    run!(s, moves, 2_000, (energy,))
    result = vcat(vec(positions(s)), first(estimate(energy)), map(attempts, collect(moves))...)
    @test (@golden string(name) result dir = GOLDEN) == result
end
