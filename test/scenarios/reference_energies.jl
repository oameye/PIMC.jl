# The exact references used by the scenario tests reach the known continuum limits.
using Test
include(joinpath(@__DIR__, "..", "helpers", "potentials.jl"))
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))

@testset "Finite-M references reach the continuum limit" begin
    @test exact_energy_1(1.0, 4000, 2) ≈ coth(0.5) rtol = 1.0e-7
    z(β) = 1 / (2sinh(β / 2))
    lnZ(β) = log((z(β)^4 + z(2β)^2) / 2)
    h = 1.0e-5
    @test exact_energy_2bosons(2.0, 4000, 2) ≈ -(lnZ(2 + h) - lnZ(2 - h)) / 2h rtol = 1.0e-6
end

@testset "Optical lattice test potential peaks at unit intensity" begin
    cyclic_3 = [2π * k / 3 for k in 0:2]
    @test normalized_intensity([0.0, 0.0], cyclic_3, 1.0) ≈ 1.0
    @test normalized_intensity([2 / √3, 0.0], cyclic_3, 1.0) ≈ 1.0
    @test normalized_intensity([0.0, 2 / 3], cyclic_3, 1.0) ≈ 1.0
end
