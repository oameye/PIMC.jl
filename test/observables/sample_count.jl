using PIMC, Test
using PIMC: observe!
include(joinpath(@__DIR__, "..", "..", "workloads", "workloads.jl"))

@testset "Observable sample count: $name" for (name, build) in pairs(WORKLOADS)
    s, _, observables = build()
    for o in observables
        @test sample_count(o) == 0
        observe!(o, s)
        @test sample_count(o) == 1
        observe!(o, s)
        @test sample_count(o) == 2
    end
end
