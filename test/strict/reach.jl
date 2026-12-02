# The sampler is decoupled from the setup-only dependencies. QuadGK and SpecialFunctions
# tabulate the contact propagator at construction; nothing a run, a thermalisation or a
# measurement of any workload reaches, in the optimised call graph read by
# StrictMode.reach_report, is defined in them.
# Run: julia --project=test/strict test/strict/reach.jl
using PIMC, StrictMode, Test
using PIMC: measure!, prepare_interaction
include(joinpath(@__DIR__, "..", "..", "workloads", "workloads.jl"))

loaded(name) = only(m for m in values(Base.loaded_modules) if nameof(m) === name)
const SETUP_ONLY = (loaded(:QuadGK), loaded(:SpecialFunctions))

# The call graph was read in full and holds no function of `mod`.
function avoids(f, types, mod)
    report = StrictMode.reach_report(f, types; mod)
    return report.unread == 0 && report.dynamic == 0 && isempty(report.functions)
end

@testset "setup reaches $(nameof(mod))" for mod in SETUP_ONLY
    types = (ContactInteraction2D, Int, Float64, Float64)
    @test !isempty(StrictMode.reach_report(prepare_interaction, types; mod).functions)
end

@testset "workload $name avoids $(nameof(mod))" for (name, build) in pairs(WORKLOADS), mod in SETUP_ONLY
    s, moves, measurements = thermalised(build; steps = 200)
    @test avoids(run!, (typeof(s), typeof(moves), Int, typeof(measurements)), mod)
    @test avoids(thermalise!, (typeof(s), typeof(moves), Int), mod)
    for m in measurements
        @test avoids(measure!, (typeof(m), typeof(s)), mod)
    end
end
