# Gate 2: every struct defined in PIMC has concretely typed fields (CheckConcreteStructs).
using PIMC, CheckConcreteStructs, Test

@testset "concrete fields" begin
    @test all_concrete(PIMC)
end
