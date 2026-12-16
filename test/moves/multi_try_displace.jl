# MultiTryDisplace construction, state_io round-trip, and exact finite-M stationarity
# on HostLoop. (Workgroup-per-chain GPU parity is in test/gpu/worm_warp_multitry.jl.)
using PathIntegralMonteCarlo, Test
using PathIntegralMonteCarlo: ChainLast, HostLoop, check_invariants
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))

@testset "MultiTryDisplace: construction, state_io, and exact detailed balance" begin
    @test_throws ArgumentError MultiTryDisplace(0.0)
    @test_throws ArgumentError MultiTryDisplace(-1.0)
    @test_throws ArgumentError MultiTryDisplace(1.0; trials = 0)
    @test_throws ArgumentError MultiTryDisplace(1.0; trials = -2)
    m = MultiTryDisplace(0.5; trials = 8, weight = 2.0)
    @test move_size(m) == 0.5

    # Stationarity with MultiTryDisplace dominating the chain (weight = 9) on 2 interacting bosons
    β, M, d, κ = 1.0, 10, 2, 2.0
    s = System(HarmonicTrap(1.0), HarmonicInteraction(κ); N = 2, M, β, L = 16.0, dim = d, seed = 106, initial_extent = 2.0)
    moves = (MultiTryDisplace(1.0; trials = 8, weight = 9), Reshape(5), Permute(5))
    ex = KernelEx(HostLoop(); layout = ChainLast())
    r = Replicas(s, moves; count = 16, executor = ex)
    thermalise!(r; steps = 2_000, executor = ex)
    obs = (ThermodynamicEnergy(s), VirialEnergy(s))
    measure!(r, obs; steps = 6_000, every = 10, executor = ex)
    exact = exact_energy_2(β, M, d; κ, bosons = true)
    e = estimate(obs[1])
    ev = estimate(obs[2])
    @test abs(e.mean - exact) < 4 * max(e.error, replica_error(obs[1]))
    @test abs(ev.mean - exact) < 4 * max(ev.error, replica_error(obs[2]))
    @test check_invariants(r)

    # state_io round-trip
    s_io = System(HarmonicTrap(1.0); N = 2, M = 6, β = 1.0, L = 12.0, seed = 107)
    moves_io = (MultiTryDisplace(0.8; trials = 4), Reshape(3))
    obs_io = (ThermodynamicEnergy(s_io),)
    thermalise!(s_io, moves_io; steps = 50)
    measure!(s_io, moves_io, obs_io; steps = 50, every = 10)
    buf = IOBuffer()
    write_state(buf, s_io, moves_io, obs_io)
    seekstart(buf)
    s_io2 = System(HarmonicTrap(1.0); N = 2, M = 6, β = 1.0, L = 12.0, seed = 999)
    moves_io2 = (MultiTryDisplace(0.1; trials = 4), Reshape(3))
    obs_io2 = (ThermodynamicEnergy(s_io2),)
    read_state!(buf, s_io2, moves_io2, obs_io2)
    @test move_size(moves_io2[1]) == move_size(moves_io[1])
    @test attempts(moves_io2[1]) == attempts(moves_io[1])
    @test positions(s_io2) == positions(s_io)
end
