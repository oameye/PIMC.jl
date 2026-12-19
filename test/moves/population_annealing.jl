# Population annealing on Replicas (docs/derivations.md §25, ADR 0090):
# exact finite-M free-energy difference Δ(βF) = -ln(Z_M(β_f)/Z_M(β_0)) and final equilibrium
# energy on a 2D harmonic oscillator and a 2D interacting harmonic boson pair, SerialEx/ThreadedEx
# parity, family-size diagnostics, invariants, and boundary validation.
# (KernelAbstractions.CPU() parity is in test/gpu/smoke.jl and test/gpu/extras.jl.)
using PathIntegralMonteCarlo, Test
using PathIntegralMonteCarlo: HostLoop, check_invariants
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))

# Exact finite-M log partition function for N = 1 in a d-dimensional harmonic trap (ω = 1).
exact_lnZ_1(β, M, d) = d * mode_lnz(periodic(M), β / M, 1.0)

# Exact finite-M log partition function for N = 2 bosons in a d-dimensional harmonic trap
# with pair interaction κ r²/2.
exact_lnZ_2bosons(β, M, d; κ) = log(pair_ladder(β, M, d, 2; κ)[1][3])

@testset "2D harmonic oscillator: exact finite-M Δ(βF) and final energy" begin
    M, d = 8, 2
    β0, βf = 0.5, 2.0
    schedule = collect(range(β0, βf; length = 10))
    exact_dβF = -(exact_lnZ_1(βf, M, d) - exact_lnZ_1(β0, M, d))
    exact_E = exact_energy_1(βf, M, d)

    nruns = 4
    dβFs = Float64[]
    ex = KernelEx(HostLoop())
    local last_r
    for run in 1:nruns
        s = System(HarmonicTrap(1.0); N = 1, M, β = β0, L = 24.0, dim = d, seed = 200 + run, initial_extent = 2.0)
        moves = (Displace(1.0), Reshape(4))
        r = Replicas(s, moves; count = 64, executor = ex)
        res = anneal!(r, schedule; steps_per_stage = 200, thermalise_initial = 500, executor = ex)
        @test res isa AnnealingResult
        @test res.schedule == schedule
        @test isapprox(res.log_Z_ratio, sum(res.stage_log_Q); rtol = 1.0e-12)
        @test res.free_energy_diff == -res.log_Z_ratio
        @test check_invariants(r)
        push!(dβFs, res.free_energy_diff)
        last_r = r
    end
    mean_dβF = sum(dβFs) / nruns
    se_dβF = sqrt(sum(x -> (x - mean_dβF)^2, dβFs) / (nruns * (nruns - 1)))
    @info "PA 2D harmonic oscillator Δ(βF)" exact_dβF mean_dβF se_dβF
    @test abs(mean_dβF - exact_dβF) < 4 * max(se_dβF, 1.0e-3)

    sf = System(HarmonicTrap(1.0); N = 1, M, β = βf, L = 24.0, dim = d, seed = 1)
    obs = (E = ThermodynamicEnergy(sf),)
    measure!(last_r, obs; steps = 1_500, every = 10, executor = ex)
    e = estimate(obs.E)
    @info "PA 2D harmonic oscillator final energy" exact_E e replica_error(obs.E)
    @test agrees(e, exact_E)
    @test abs(e.mean - exact_E) < 4 * replica_error(obs.E)
end

@testset "2D interacting harmonic boson pair (N = 2): exact finite-M Δ(βF) and energy" begin
    M, d, κ = 8, 2, 2.0
    β0, βf = 0.5, 1.5
    schedule = collect(range(β0, βf; length = 10))
    exact_dβF = -(exact_lnZ_2bosons(βf, M, d; κ) - exact_lnZ_2bosons(β0, M, d; κ))
    exact_E = exact_energy_2(βf, M, d; κ, bosons = true)

    nruns = 4
    dβFs = Float64[]
    ex = KernelEx(HostLoop())
    local last_r
    for run in 1:nruns
        s = System(
            HarmonicTrap(1.0), HarmonicInteraction(κ);
            N = 2, M, β = β0, L = 20.0, dim = d, seed = 300 + run, initial_extent = 2.0,
        )
        moves = (Displace(1.0), Reshape(4), Permute(4))
        r = Replicas(s, moves; count = 64, executor = ex)
        res = anneal!(r, schedule; steps_per_stage = 250, thermalise_initial = 800, executor = ex)
        @test check_invariants(r)
        push!(dβFs, res.free_energy_diff)
        last_r = r
    end
    mean_dβF = sum(dβFs) / nruns
    se_dβF = sqrt(sum(x -> (x - mean_dβF)^2, dβFs) / (nruns * (nruns - 1)))
    @info "PA 2D interacting harmonic pair Δ(βF)" exact_dβF mean_dβF se_dβF
    @test abs(mean_dβF - exact_dβF) < 4 * max(se_dβF, 1.0e-3)

    sf = System(HarmonicTrap(1.0), HarmonicInteraction(κ); N = 2, M, β = βf, L = 20.0, dim = d, seed = 1)
    obs = (E = ThermodynamicEnergy(sf),)
    measure!(last_r, obs; steps = 2_000, every = 10, executor = ex)
    e = estimate(obs.E)
    @info "PA 2D interacting harmonic pair final energy" exact_E e replica_error(obs.E)
    @test agrees(e, exact_E)
    @test abs(e.mean - exact_E) < 4 * replica_error(obs.E)
end

@testset "SerialEx and ThreadedEx agreement and TakahashiImada invariants" begin
    M, d, κ = 6, 2, 1.0
    β0, βf = 0.5, 1.2
    schedule = [0.5, 0.8, 1.2]
    s = System(
        HarmonicTrap(1.0), HarmonicInteraction(κ);
        N = 2, M, β = β0, L = 20.0, dim = d, action = TakahashiImada(), seed = 501, initial_extent = 2.0,
    )
    moves = (Displace(1.0), Reshape(3), Permute(3))
    r_serial = Replicas(s, moves; count = 8, executor = SerialEx())
    r_threaded = Replicas(s, moves; count = 8, executor = ThreadedEx())
    res_serial = anneal!(r_serial, schedule; steps_per_stage = 50, thermalise_initial = 100, executor = SerialEx())
    res_threaded = anneal!(r_threaded, schedule; steps_per_stage = 50, thermalise_initial = 100, executor = ThreadedEx())
    @test check_invariants(r_serial)
    @test check_invariants(r_threaded)
    @test res_serial.log_Z_ratio == res_threaded.log_Z_ratio
    @test res_serial.entropic_family_size == res_threaded.entropic_family_size
    @test res_serial.mean_square_family_size == res_threaded.mean_square_family_size
end

@testset "family-size diagnostics: bounds, ordering, and identity schedule" begin
    R = 64
    s = System(HarmonicTrap(1.0); N = 1, M = 8, β = 0.5, L = 24.0, dim = 1, seed = 601)
    moves = (Displace(1.0), Reshape(4))
    ex = KernelEx(HostLoop())

    # Identity schedule [0.5, 0.5]: all weights are 1, log_Q = 0, rho_s = rho_t = 1
    r_id = Replicas(s, moves; count = R, executor = ex)
    res_id = anneal!(r_id, [0.5, 0.5]; steps_per_stage = 0, executor = ex)
    @test res_id.log_Z_ratio == 0.0
    @test res_id.free_energy_diff == 0.0
    @test isapprox(res_id.entropic_family_size[1], 1.0; atol = 1.0e-12)
    @test isapprox(res_id.mean_square_family_size[1], 1.0; atol = 1.0e-12)
    @test check_invariants(r_id)

    # Cooling schedule: 1 <= rho_s <= rho_t <= R at every stage
    schedule = collect(range(0.5, 2.0; length = 8))
    r = Replicas(s, moves; count = R, executor = ex)
    res = anneal!(r, schedule; steps_per_stage = 100, thermalise_initial = 500, executor = ex)
    @test length(res.stage_log_Q) == length(schedule) - 1
    @test length(res.entropic_family_size) == length(schedule) - 1
    @test length(res.mean_square_family_size) == length(schedule) - 1
    for k in eachindex(res.entropic_family_size)
        rs = res.entropic_family_size[k]
        rt = res.mean_square_family_size[k]
        @test 1.0 - 1.0e-12 <= rs <= rt + 1.0e-12
        @test rt <= R + 1.0e-12
    end
    @test res.entropic_family_size[end] >= res.entropic_family_size[1] - 1.0e-12
    @test res.mean_square_family_size[end] >= res.mean_square_family_size[1] - 1.0e-12
end

@testset "boundary ArgumentError validation" begin
    s = System(HarmonicTrap(1.0); N = 1, M = 8, β = 0.5, L = 24.0, dim = 1, seed = 701)
    moves = (Displace(1.0), Reshape(4))
    ex = KernelEx(HostLoop())
    r = Replicas(s, moves; count = 4, executor = ex)

    # Fewer than 2 stages
    @test_throws ArgumentError anneal!(r, [0.5]; steps_per_stage = 10, executor = ex)
    @test_throws ArgumentError anneal!(r, Float64[]; steps_per_stage = 10, executor = ex)
    # Non-positive or non-finite β
    @test_throws ArgumentError anneal!(r, [0.5, 0.0]; steps_per_stage = 10, executor = ex)
    @test_throws ArgumentError anneal!(r, [0.5, -1.0]; steps_per_stage = 10, executor = ex)
    @test_throws ArgumentError anneal!(r, [0.5, Inf]; steps_per_stage = 10, executor = ex)
    @test_throws ArgumentError anneal!(r, [0.5, NaN]; steps_per_stage = 10, executor = ex)
    # Mismatched starting β
    @test_throws ArgumentError anneal!(r, [1.0, 2.0]; steps_per_stage = 10, executor = ex)
    # Negative steps
    @test_throws ArgumentError anneal!(r, [0.5, 1.0]; steps_per_stage = -1, executor = ex)
    @test_throws ArgumentError anneal!(r, [0.5, 1.0]; steps_per_stage = 10, thermalise_initial = -1, executor = ex)

    # Grand-canonical system rejected
    sgc = System(HarmonicTrap(1.0); N = 1, M = 8, β = 0.5, L = 24.0, dim = 1, ensemble = GrandCanonical(0.0; capacity = 4), seed = 702)
    rgc = Replicas(sgc, worm_moves(sgc); count = 2, executor = SerialEx())
    @test_throws ArgumentError anneal!(rgc, [0.5, 1.0]; steps_per_stage = 10, executor = SerialEx())

    # Open worm (Sector.G) rejected
    sw = System(HarmonicTrap(1.0); N = 1, M = 8, β = 0.5, L = 24.0, dim = 1, seed = 703)
    wm = worm_moves(sw)
    # Worm moves (OpenClose) rejected even in Sector.Z
    rw_z = Replicas(sw, wm; count = 2, executor = SerialEx())
    @test_throws ArgumentError anneal!(rw_z, [0.5, 1.0]; steps_per_stage = 10, executor = SerialEx())
    thermalise!(sw, wm; steps = 500)
    to_sector!(sw, wm, Sector.G)
    rw = Replicas(sw, wm; count = 2, executor = SerialEx())
    @test_throws ArgumentError anneal!(rw, [0.5, 1.0]; steps_per_stage = 10, executor = SerialEx())

    # Unsupported executors rejected
    @test_throws ArgumentError anneal!(r, [0.5, 1.0]; steps_per_stage = 10, executor = MPIEx(nothing))
    @test_throws ArgumentError anneal!(r, [0.5, 1.0]; steps_per_stage = 10, executor = DistributedEx())
    @test_throws ArgumentError anneal!(r, [0.5, 1.0]; steps_per_stage = 10, executor = CheckerboardEx())
    @test_throws ArgumentError anneal!(r, [0.5, 1.0]; steps_per_stage = 10, executor = KernelEx(HostLoop(), identity, [1, 2]))
    @test_throws ArgumentError anneal!(r, [0.5, 1.0]; steps_per_stage = 10, executor = KernelEx(Val(:fake_backend)))

    # τ-tabulated interaction rejected when τ changes
    sc = System(NoPotential(), ContactInteraction(1.0; rmax = 2.0, ngrid = 20); N = 2, M = 8, β = 0.5, L = 16.0, dim = 2, seed = 704)
    rc = Replicas(sc, (Displace(1.0), Reshape(4)); count = 2, executor = SerialEx())
    @test_throws ArgumentError anneal!(rc, [0.5, 1.0]; steps_per_stage = 10, executor = SerialEx())
end

@testset "Anisotropic interaction (EwaldDipolar) annealing invariants" begin
    s = System(
        NoPotential(), EwaldDipolarInteraction(0.5; axis = (0.0, 0.0, 1.0));
        N = 2, M = 4, β = 0.4, L = 6.0, dim = 3, seed = 706,
    )
    moves = (Displace(0.5), Reshape(2))
    r = Replicas(s, moves; count = 4, executor = SerialEx())
    res = anneal!(r, [0.4, 0.6, 0.8]; steps_per_stage = 20, thermalise_initial = 20, executor = SerialEx())
    @test isfinite(res.log_Z_ratio)
    @test check_invariants(r)
end

# Under Chin the incremental weight of a stage carries the parity-dependent potential term of
# every slice, so Δ(βF) is compared with the exact Chin partition function (docs/derivations.md
# §23). On four beads from β = 1 to 4 it lies 0.15 (one particle, about four standard errors)
# and 0.80 (the pair, about fifteen) above the primitive one.
@testset "Chin action: exact finite-M Δ(βF), $label" for (label, U, N, moves, executor) in (
        ("one particle, HostLoop", NoInteraction(), 1, () -> (Displace(1.0), Reshape(3)), KernelEx(HostLoop())),
        ("interacting boson pair, HostLoop", HarmonicInteraction(1.0), 2, () -> (Displace(1.0), Reshape(3), Permute(3)), KernelEx(HostLoop())),
        ("interacting boson pair, SerialEx", HarmonicInteraction(1.0), 2, () -> (Displace(1.0), Reshape(3), Permute(3)), SerialEx()),
    )
    M, d, α, κ = 4, 2, 0.3, 1.0
    β0, βf = 1.0, 4.0
    schedule = collect(range(β0, βf; length = 13))
    lnZ(β) = N == 1 ? d * chin_mode_lnz(chin_cell_angles(M, true), β / M, 1.0, α) :
        log(chin_pair_ladder(β, M, d, 2, α; κ)[1][3])
    exact_dβF = -(lnZ(βf) - lnZ(β0))
    nruns = 8
    dβFs = Float64[]
    for run in 1:nruns
        s = System(HarmonicTrap(1.0), U; N, M, β = β0, L = 20.0, dim = d, action = Chin(; α), seed = 700 + run, initial_extent = 2.0)
        r = Replicas(s, moves(); count = 64, executor = SerialEx())
        res = anneal!(r, schedule; steps_per_stage = 250, thermalise_initial = 800, executor)
        @test check_invariants(r)
        push!(dβFs, res.free_energy_diff)
    end
    mean_dβF = sum(dβFs) / nruns
    se_dβF = sqrt(sum(x -> (x - mean_dβF)^2, dβFs) / (nruns * (nruns - 1)))
    @info "PA Chin Δ(βF), $label" exact_dβF mean_dβF se_dβF
    @test abs(mean_dβF - exact_dβF) < 4 * max(se_dβF, 1.0e-3)
end
