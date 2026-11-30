using PIMC, JET, Test

@testset "JET" begin
    JET.test_package(PIMC; target_modules = (PIMC,))
end
