using Test

@testset "Optical lattice test potential" begin
    cyclic_3 = [2π * k / 3 for k in 0:2]
    @test normalized_intensity([0.0, 0.0], cyclic_3, 1.0) ≈ 1.0
    @test normalized_intensity([2 / √3, 0.0], cyclic_3, 1.0) ≈ 1.0
    @test normalized_intensity([0.0, 2 / 3], cyclic_3, 1.0) ≈ 1.0
end

@testset "Exact reference energies reach the continuum limit" begin
    @test exact_energy_1(1.0, 4000, 2) ≈ coth(0.5) rtol = 1e-7
    z(β) = 1 / (2sinh(β / 2))
    lnZ(β) = log((z(β)^4 + z(2β)^2) / 2)
    h = 1e-5
    @test exact_energy_2bosons(2.0, 4000, 2) ≈ -(lnZ(2 + h) - lnZ(2 - h)) / 2h rtol = 1e-6
end
