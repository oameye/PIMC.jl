# Gate 7: a short seeded run reproduces its recorded result. The sampled chain (bead
# positions and move attempts) must be bit-identical, so a pure refactor cannot change what
# is sampled. Estimators may be re-associated, so the energy is compared within 1000 ULP.
# Re-record (delete test/golden/ and run locally) only for an intended change of the physics
# or of the random-draw order, and say so in the commit.
# Run: julia --project=test/strict test/quality/golden.jl
using PIMC, StrictMode, Test
include(joinpath(@__DIR__, "..", "..", "workloads", "workloads.jl"))

const GOLDEN = joinpath(@__DIR__, "..", "golden")

@testset "golden $name" for (name, build) in pairs(WORKLOADS)
    s, moves, measurements = build(; seed = 42)
    thermalise!(s, moves, 2_000)
    energy = Energy()
    run!(s, moves, 2_000, (energy,))
    chain = vcat(vec(positions(s)), map(Float64 ∘ attempts, collect(moves)))
    @test (@golden "$(name)_chain" chain dir = GOLDEN) == chain
    E = first(estimate(energy))
    @test (@golden "$(name)_energy" E dir = GOLDEN ulps = 1000) == E
end
