# Every struct defined in PIMC has concretely typed fields (CheckConcreteStructs).
using PathIntegralMonteCarlo, CheckConcreteStructs, Test

@testset "concrete fields" begin
    @test all_concrete(PathIntegralMonteCarlo)
end
