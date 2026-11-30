using PIMC, Test
using PIMC: potential, virial

fd_virial(V, x; h = 1.0e-6) = sum(x[i] * (potential(V, x .+ h .* (1:length(x) .== i)) - potential(V, x .- h .* (1:length(x) .== i))) / 2h for i in eachindex(x))

@testset "Harmonic trap" begin
    V = HarmonicTrap(2.0)
    @test potential(V, [1.0, 2.0]) ≈ 5.0
    @test virial(V, [1.0, 2.0]) ≈ 10.0
end

@testset "Optical lattices" begin
    for lattice in (IntegerLattice.Square, IntegerLattice.N25, IntegerLattice.N65)
        V = OpticalLattice(3.0, lattice; scale = 0.7)
        @test potential(V, [0.0, 0.0]) ≈ 3.0      # all beams in phase at the origin
        x = [0.31, -0.17]
        @test virial(V, x) ≈ fd_virial(V, x) rtol = 1.0e-6
    end
    hex = OpticalLattice(1.0, [2π * k / 3 for k in 0:2])
    @test potential(hex, [2 / √3, 0.0]) ≈ 1.0
    @test potential(hex, [0.0, 2 / 3]) ≈ 1.0
end
