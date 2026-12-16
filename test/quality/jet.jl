using PathIntegralMonteCarlo, JET, Test

@testset "JET" begin
    JET.test_package(PathIntegralMonteCarlo; target_modules = (PathIntegralMonteCarlo,))
end
