using PathIntegralMonteCarlo, Aqua, Test

@testset "Aqua" begin
    Aqua.test_all(PathIntegralMonteCarlo)
end

@testset "Every public name is documented" begin
    @test isempty(Docs.undocumented_names(PathIntegralMonteCarlo))
end
