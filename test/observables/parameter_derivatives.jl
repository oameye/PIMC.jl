# Exact finite-M parameter derivatives (`FreeEnergyDerivative`, `ParameterDerivative`,
# `Parameter`, and the public extension hooks; ADR 0118, docs/derivations.md §33).
using PIMC, Test
using PIMC:
    has_parameter_derivative, potential_parameter_derivative,
    potential_and_gradient_parameter_derivative!, pair_action, pair_action_derivative,
    pair_action_parameter_derivative, has_pair_action_mixed_derivative,
    pair_action_mixed_derivative, pair_gradient, pair_gradient_parameter_derivative,
    action_parameter_derivative, prepare_interaction, observe!, potential,
    potential_and_gradient!
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "lieb_liniger.jl"))
include(joinpath(@__DIR__, "..", "helpers", "contact.jl"))
include(joinpath(@__DIR__, "..", "helpers", "calibration.jl"))

# Central finite difference helper.
central_diff(f, x, h) = (f(x + h) - f(x - h)) / (2h)

# Exact finite-M ln Z of N=2 bosons in HarmonicTrap(k) + HarmonicInteraction(κ) under
# Primitive, TakahashiImada, or Chin(α) (reusing the exact mode helpers from references.jl).
function exact_pair_lnZ(β, M, d; k = 1.0, κ = 1.0, action = Primitive())
    τ = β / M
    ω_cm = sqrt(k)
    ω_rel = sqrt(k + 2κ)
    if action isa Primitive
        cm = d * mode_lnz(periodic(M), τ, ω_cm)
        z1 = exp(d * mode_lnz(periodic(M), τ, ω_rel))
        z2 = exp(d * mode_lnz(antiperiodic(M), τ, ω_rel))
        return cm + log((z1 + z2) / 2)
    elseif action isa TakahashiImada
        cm = d * mode_lnz(periodic(M), τ, ti_frequency(τ, ω_cm))
        z1 = exp(d * mode_lnz(periodic(M), τ, ti_frequency(τ, ω_rel)))
        z2 = exp(d * mode_lnz(antiperiodic(M), τ, ti_frequency(τ, ω_rel)))
        return cm + log((z1 + z2) / 2)
    else
        α = action.α
        cm = d * chin_mode_lnz(chin_cell_angles(M, true), τ, ω_cm, α)
        z1 = exp(d * chin_mode_lnz(chin_cell_angles(M, true), τ, ω_rel, α))
        z2 = exp(d * chin_mode_lnz(chin_cell_angles(M, false), τ, ω_rel, α))
        return cm + log((z1 + z2) / 2)
    end
end

@testset "Unit checks: potential parameter derivatives vs finite differences" begin
    x = [0.35, -0.62]
    g_p, g_m, dg = zeros(2), zeros(2), zeros(2)
    ϵ = 1.0e-6

    # HarmonicTrap(k)
    k = 1.7
    V_h = HarmonicTrap(k)
    @test has_parameter_derivative(V_h)
    @test isapprox(potential_parameter_derivative(V_h, x), central_diff(kv -> potential(HarmonicTrap(kv), x), k, ϵ); rtol = 1.0e-9)
    dv = potential_and_gradient_parameter_derivative!(dg, V_h, x)
    @test dv === potential_parameter_derivative(V_h, x)
    potential_and_gradient!(g_p, HarmonicTrap(k + ϵ), x)
    potential_and_gradient!(g_m, HarmonicTrap(k - ϵ), x)
    @test isapprox(dg, (g_p .- g_m) ./ (2ϵ); rtol = 1.0e-9)

    # OpticalLattice (paired and unpaired, including depth = 0)
    for (angles, depth) in ((lattice_angles(1), 3.0), ([0.0, 2π / 3, 4π / 3], 2.5), (lattice_angles(1), 0.0))
        V_l = OpticalLattice(depth, angles; scale = 0.5)
        @test has_parameter_derivative(V_l)
        @test isapprox(potential_parameter_derivative(V_l, x), central_diff(dv0 -> potential(OpticalLattice(dv0, angles; scale = 0.5), x), depth, ϵ); rtol = 1.0e-9)
        dv = potential_and_gradient_parameter_derivative!(dg, V_l, x)
        @test isapprox(dv, potential_parameter_derivative(V_l, x); atol = 1.0e-14)
        potential_and_gradient!(g_p, OpticalLattice(depth + ϵ, angles; scale = 0.5), x)
        potential_and_gradient!(g_m, OpticalLattice(depth - ϵ, angles; scale = 0.5), x)
        @test isapprox(dg, (g_p .- g_m) ./ (2ϵ); rtol = 1.0e-9)
    end

    # StandingWaves (amplitude scale α at α = 1)
    V_sw = StandingWaves(2.5, (0:3) .* (π / 4))
    @test has_parameter_derivative(V_sw)
    @test isapprox(potential_parameter_derivative(V_sw, x), central_diff(a -> potential(StandingWaves(2.5 * a, (0:3) .* (π / 4)), x), 1.0, ϵ); rtol = 1.0e-9)
    dv = potential_and_gradient_parameter_derivative!(dg, V_sw, x)
    @test dv === potential_parameter_derivative(V_sw, x)
    potential_and_gradient!(g_p, StandingWaves(2.5 * (1 + ϵ), (0:3) .* (π / 4)), x)
    potential_and_gradient!(g_m, StandingWaves(2.5 * (1 - ϵ), (0:3) .* (π / 4)), x)
    @test isapprox(dg, (g_p .- g_m) ./ (2ϵ); rtol = 1.0e-9)

    @test !has_parameter_derivative(NoPotential())
end

@testset "Unit checks: interaction parameter and mixed derivatives vs finite differences" begin
    ϵ = 1.0e-6

    # HarmonicInteraction
    κ = 1.8
    U_h = HarmonicInteraction(κ)
    @test has_parameter_derivative(U_h) && has_pair_action_mixed_derivative(U_h)
    @test isapprox(pair_action_parameter_derivative(U_h, 0.3, 0.5, 0.04, 0.1, 0.5), central_diff(k -> pair_action(HarmonicInteraction(k), 0.3, 0.5, 0.04, 0.1, 0.5), κ, ϵ); rtol = 1.0e-9)
    @test isapprox(pair_action_mixed_derivative(U_h, 0.3, 0.5, 0.04, 0.1, 0.5), central_diff(k -> pair_action_derivative(HarmonicInteraction(k), 0.3, 0.5, 0.04, 0.1, 0.5), κ, ϵ); rtol = 1.0e-9)
    @test isapprox(pair_gradient_parameter_derivative(U_h, 0.3), central_diff(k -> pair_gradient(HarmonicInteraction(k), 0.3), κ, ϵ); rtol = 1.0e-9)

    # LiebLinigerInteraction (ordinary, crossing, and asymptotic z ≥ 8)
    for (g, rr, rr′, dd, τ) in ((1.5, 0.25, 0.36, 0.04, 0.1), (4.0, 0.01, 0.02, 0.09, 0.05), (25.0, 0.04, 0.09, 0.01, 0.2))
        U = LiebLinigerInteraction(g)
        @test has_parameter_derivative(U) && has_pair_action_mixed_derivative(U)
        @test isapprox(pair_action_parameter_derivative(U, rr, rr′, dd, τ, 0.5), central_diff(gv -> pair_action(LiebLinigerInteraction(gv), rr, rr′, dd, τ, 0.5), g, ϵ * g); rtol = 1.0e-7)
        @test isapprox(pair_action_mixed_derivative(U, rr, rr′, dd, τ, 0.5), central_diff(gv -> pair_action_derivative(LiebLinigerInteraction(gv), rr, rr′, dd, τ, 0.5), g, ϵ * g); rtol = 1.0e-6)
    end

    # ContactPropagator (∂/∂(ln a) and ∂²/(∂τ ∂(ln a))):
    # Up and Um have slightly shifted radial grids [a ± δa, rmax], so bilinear interpolation
    # adds O(Δr²) grid-shift error; at ngrid = 200 the agreement is ~1e-4.
    g0, τ, λ = 1.2, 0.05, 0.5
    lna = -2π / g0
    δ = 1.0e-4
    U0 = prepare_interaction(ContactInteraction(g0; rmax = 2.5, ngrid = 200, rtol = 1.0e-10), 2, τ, λ)
    Up = prepare_interaction(ContactInteraction(-2π / (lna + δ); rmax = 2.5, ngrid = 200, rtol = 1.0e-10), 2, τ, λ)
    Um = prepare_interaction(ContactInteraction(-2π / (lna - δ); rmax = 2.5, ngrid = 200, rtol = 1.0e-10), 2, τ, λ)
    @test has_parameter_derivative(U0) && has_pair_action_mixed_derivative(U0)
    rr, rr′, dd = 0.09, 0.16, 0.05
    du_an = pair_action_parameter_derivative(U0, rr, rr′, dd, τ, λ)
    du_fd = (pair_action(Up, rr, rr′, dd, τ, λ) - pair_action(Um, rr, rr′, dd, τ, λ)) / (2δ)
    @test isapprox(du_an, du_fd; rtol = 2.0e-4)
    d2u_an = pair_action_mixed_derivative(U0, rr, rr′, dd, τ, λ)
    d2u_fd = (pair_action_derivative(Up, rr, rr′, dd, τ, λ) - pair_action_derivative(Um, rr, rr′, dd, τ, λ)) / (2δ)
    @test isapprox(d2u_an, d2u_fd; rtol = 5.0e-4)

    # ScaledInteraction
    S = ScaledInteraction(HarmonicInteraction(2.0), 0.6)
    @test has_parameter_derivative(S) && has_pair_action_mixed_derivative(S)
    @test isapprox(pair_action_parameter_derivative(S, 0.3, 0.5, 0.04, 0.1, 0.5), pair_action(HarmonicInteraction(2.0), 0.3, 0.5, 0.04, 0.1, 0.5); rtol = 1.0e-14)
    @test isapprox(pair_action_mixed_derivative(S, 0.3, 0.5, 0.04, 0.1, 0.5), pair_action_derivative(HarmonicInteraction(2.0), 0.3, 0.5, 0.04, 0.1, 0.5); rtol = 1.0e-14)

    @test !has_parameter_derivative(NoInteraction())
    @test !has_parameter_derivative(HardRodInteraction(0.2))
end

@testset "Error validation" begin
    s_free = System(NoPotential(); N = 2, M = 8, β = 1.0, L = 4.0, dim = 2, seed = 1)
    @test_throws ArgumentError FreeEnergyDerivative(s_free; parameter = Parameter.Interaction)
    @test_throws ArgumentError FreeEnergyDerivative(s_free; parameter = Parameter.Potential)
    @test_throws ArgumentError FreeEnergyDerivative(s_free; parameter = Parameter.ChemicalPotential)

    s_rod0 = System(NoPotential(), ScaledInteraction(HardRodInteraction(0.2), 0.0); N = 2, M = 8, β = 1.0, L = 6.0, dim = 1, seed = 1)
    @test_throws ArgumentError FreeEnergyDerivative(s_rod0; parameter = Parameter.Interaction)

    s_pair = System(HarmonicTrap(1.0), HarmonicInteraction(1.0); N = 2, M = 8, β = 1.0, L = 16.0, seed = 1, initial_extent = 2.0)
    @test_throws ArgumentError ParameterDerivative(s_pair, Density(s_pair); parameter = Parameter.Interaction)

    s_chin = System(HarmonicTrap(1.0), HarmonicInteraction(1.0); N = 2, M = 8, β = 1.0, L = 16.0, action = Chin(; α = 0.2), seed = 1, initial_extent = 2.0)
    @test_throws ArgumentError ParameterDerivative(s_chin, RotationalSuperfluidFraction(s_chin; rmax = 4.0); parameter = Parameter.Interaction)
end

@testset "Exact finite-M PIMC parameter derivatives" begin
    pulls = Float64[]
    function record_pull(est, exact, label)
        z = (est.mean - exact) / est.error
        @test abs(z) < 4.5
        push!(pulls, z)
        return z
    end

    # 1. Primitive 2D interacting harmonic pair (N=2, M=8, β=1.0, κ=1.5):
    #    ∂F/∂κ, ∂F/∂k, ∂E/∂κ, ∂⟨r²⟩/∂κ, ∂f_exch/∂κ
    let β = 1.0, M = 8, d = 2, κ = 1.5, k = 1.0, ϵ = 1.0e-5
        s = System(HarmonicTrap(k), HarmonicInteraction(κ); N = 2, M, β, L = 16.0, dim = d, seed = 401, initial_extent = 2.0)
        moves = canonical_moves(s)
        dF_κ = FreeEnergyDerivative(s; parameter = Parameter.Interaction)
        dF_k = FreeEnergyDerivative(s; parameter = Parameter.Potential)
        dE_κ = ParameterDerivative(s, ThermodynamicEnergy(s); parameter = Parameter.Interaction)
        dr2_κ = ParameterDerivative(s, PairDistance(s; rmax = 6.0); parameter = Parameter.Interaction)
        dex_κ = ParameterDerivative(s, PermutationCycles(s); parameter = Parameter.Interaction)
        obs = (dF_κ, dF_k, dE_κ, dr2_κ, dex_κ)
        thermalise!(s, moves; steps = 50_000)
        measure!(s, moves, obs; steps = 600_000, every = 10)

        ex_dF_κ = -central_diff(kv -> exact_pair_lnZ(β, M, d; k, κ = kv), κ, ϵ) / β
        ex_dF_k = -central_diff(kv -> exact_pair_lnZ(β, M, d; k = kv, κ), k, ϵ) / β
        ex_dE_κ = central_diff(kv -> pair_bosons(β, M, d, 2; κ = kv)[1], κ, ϵ)
        ex_dr2_κ = central_diff(kv -> pair_bosons(β, M, d, 2; κ = kv)[2], κ, ϵ)
        ex_dex_κ = central_diff(kv -> pair_bosons(β, M, d, 2; κ = kv)[3], κ, ϵ)

        record_pull(estimate(dF_κ), ex_dF_κ, "prim dF/dκ")
        record_pull(estimate(dF_k), ex_dF_k, "prim dF/dk")
        record_pull(estimate(dE_κ), ex_dE_κ, "prim dE/dκ")
        record_pull(estimate(dr2_κ), ex_dr2_κ, "prim dr2/dκ")
        record_pull(estimate(dex_κ), ex_dex_κ, "prim dexch/dκ")
    end

    # 2. Takahashi-Imada & Chin coupled-force 2D harmonic pair (N=2, M=8, β=1.0, κ=1.5):
    #    tests force derivatives ∂_θ |F|² and shifted-bead PairDistance derivatives!
    for (act, seed) in ((TakahashiImada(), 402), (Chin(; α = 0.25), 403))
        β, M, d, κ, k, ϵ = 1.0, 8, 2, 1.5, 1.0, 1.0e-5
        s = System(HarmonicTrap(k), HarmonicInteraction(κ); N = 2, M, β, L = 16.0, dim = d, action = act, seed, initial_extent = 2.0)
        moves = canonical_moves(s)
        dF_κ = FreeEnergyDerivative(s; parameter = Parameter.Interaction)
        dF_k = FreeEnergyDerivative(s; parameter = Parameter.Potential)
        dE_κ = ParameterDerivative(s, ThermodynamicEnergy(s); parameter = Parameter.Interaction)
        dr2_κ = ParameterDerivative(s, PairDistance(s; rmax = 6.0); parameter = Parameter.Interaction)
        thermalise!(s, moves; steps = 50_000)
        measure!(s, moves, (dF_κ, dF_k, dE_κ, dr2_κ); steps = 600_000, every = 10)

        ex_dF_κ = -central_diff(kv -> exact_pair_lnZ(β, M, d; k, κ = kv, action = act), κ, ϵ) / β
        ex_dF_k = -central_diff(kv -> exact_pair_lnZ(β, M, d; k = kv, κ, action = act), k, ϵ) / β
        ex_dE_κ = act isa TakahashiImada ?
            central_diff(kv -> ti_pair_bosons(β, M, d, 2; κ = kv)[1], κ, ϵ) :
            central_diff(kv -> chin_pair_bosons(β, M, d, 2, act.α; κ = kv)[1], κ, ϵ)
        ex_dr2_κ = act isa TakahashiImada ?
            central_diff(kv -> ti_pair_r2(β, M, d; κ = kv, bosons = true), κ, ϵ) :
            central_diff(kv -> chin_pair_r2(β, M, d, act.α; κ = kv, bosons = true), κ, ϵ)

        record_pull(estimate(dF_κ), ex_dF_κ, "$(typeof(act)) dF/dκ")
        record_pull(estimate(dF_k), ex_dF_k, "$(typeof(act)) dF/dk")
        record_pull(estimate(dE_κ), ex_dE_κ, "$(typeof(act)) dE/dκ")
        record_pull(estimate(dr2_κ), ex_dr2_κ, "$(typeof(act)) dr2/dκ")
    end

    # 3. 1D Lieb-Liniger ring (N=2, M=8, β=2.0, L=4.0, g=2.0): exact 1D Tan contact ∂F/∂g and ∂E/∂g
    let β = 2.0, M = 8, L = 4.0, g = 2.0, ϵ = 1.0e-5
        s = System(NoPotential(), LiebLinigerInteraction(g); N = 2, M, β, L, dim = 1, seed = 404)
        moves = canonical_moves(s)
        dF_g = FreeEnergyDerivative(s; parameter = Parameter.Interaction)
        dE_g = ParameterDerivative(s, ThermodynamicEnergy(s); parameter = Parameter.Interaction)
        thermalise!(s, moves; steps = 50_000)
        measure!(s, moves, (dF_g, dE_g); steps = 600_000, every = 10)

        ex_dF_g = -central_diff(gv -> log(ring_pair(gv, β, L; λ = 0.5).Z), g, ϵ) / β
        ex_dE_g = central_diff(gv -> ring_pair(gv, β, L; λ = 0.5).energy, g, ϵ)

        record_pull(estimate(dF_g), ex_dF_g, "LL dF/dg (1D Tan contact)")
        record_pull(estimate(dE_g), ex_dE_g, "LL dE/dg")
    end

    # 4. 2D ContactInteraction in a harmonic trap (N=2, M=20, β=1.0, g0=1.0): 2D Tan contact ∂F/∂(ln a)
    let β = 1.0, M = 20, g0 = 1.0, ϵ = 1.0e-5
        U = ContactInteraction(g0; rmax = 2.5, ngrid = 160)
        s = System(HarmonicTrap(1.0), U; N = 2, M, β, L = 16.0, λ = 0.5, seed = 405, initial_extent = 2.0)
        moves = canonical_moves(s)
        dF_lna = FreeEnergyDerivative(s; parameter = Parameter.Interaction)
        thermalise!(s, moves; steps = 50_000)
        measure!(s, moves, (dF_lna,); steps = 600_000, every = 10)

        lna = -2π / g0
        ex_dF_lna = -central_diff(la -> log(contact_relative_sums(β, -2π / la)[1]), lna, ϵ) / β
        record_pull(estimate(dF_lna), ex_dF_lna, "2D contact dF/d(ln a)")
    end

    # 5. GrandCanonical harmonic pair (Parameter.ChemicalPotential): ∂Ω/∂μ = -⟨N⟩, ∂⟨N⟩/∂μ, ∂⟨E⟩/∂μ
    let β = 1.0, M = 8, d = 2, κ = 0.5, μ = 1.0, cap = 6, ϵ = 1.0e-5
        s = System(
            HarmonicTrap(1.0), HarmonicInteraction(κ); N = 2, M, β, L = 14.0, dim = d, seed = 406,
            initial_extent = 2.0, ensemble = GrandCanonical(μ; capacity = cap),
        )
        moves = worm_moves(s)
        dΩ_μ = FreeEnergyDerivative(s; parameter = Parameter.ChemicalPotential)
        dN_μ = ParameterDerivative(s, ParticleNumber(s); parameter = Parameter.ChemicalPotential)
        dE_μ = ParameterDerivative(s, ThermodynamicEnergy(s); parameter = Parameter.ChemicalPotential)
        thermalise!(s, moves; steps = 50_000)
        measure!(s, moves, (dΩ_μ, dN_μ, dE_μ); steps = 600_000, every = 10)

        Z, E = pair_ladder(β, M, d, cap; κ)
        gc0 = grand_canonical_moments(Z, E, β, μ; V = 1.0)
        ex_dΩ_μ = -gc0.N
        ex_dN_μ = central_diff(m -> grand_canonical_moments(Z, E, β, m; V = 1.0).N, μ, ϵ)
        ex_dE_μ = central_diff(m -> grand_canonical_moments(Z, E, β, m; V = 1.0).energy, μ, ϵ)

        record_pull(estimate(dΩ_μ), ex_dΩ_μ, "GC dΩ/dμ")
        record_pull(estimate(dN_μ), ex_dN_μ, "GC dN/dμ")
        record_pull(estimate(dE_μ), ex_dE_μ, "GC dE/dμ")
    end

    # 6. ScaledInteraction thermodynamic-integration derivative ∂F/∂scale
    let β = 1.0, M = 8, d = 2, κ0 = 2.0, α = 0.75, ϵ = 1.0e-5
        s = System(HarmonicTrap(1.0), ScaledInteraction(HarmonicInteraction(κ0), α); N = 2, M, β, L = 16.0, dim = d, seed = 407, initial_extent = 2.0)
        moves = canonical_moves(s)
        dF_α = FreeEnergyDerivative(s; parameter = Parameter.Interaction)
        thermalise!(s, moves; steps = 50_000)
        measure!(s, moves, (dF_α,); steps = 400_000, every = 10)

        ex_dF_α = -central_diff(a -> exact_pair_lnZ(β, M, d; k = 1.0, κ = a * κ0), α, ϵ) / β
        record_pull(estimate(dF_α), ex_dF_α, "ScaledInteraction dF/dα")
    end

    @test allunique(pulls)
    @test unbiased(pulls)
    @test calibrated(pulls)
end

@testset "Replicas, pooling, and state_io round-trip" begin
    s = System(HarmonicTrap(1.0), HarmonicInteraction(1.5); N = 2, M = 8, β = 1.0, L = 16.0, seed = 410, initial_extent = 2.0)
    moves = canonical_moves(s)
    r_ser = Replicas(s, moves; count = 2, executor = SerialEx())
    r_thr = Replicas(s, moves; count = 2, executor = ThreadedEx())
    thermalise!(r_ser; steps = 1_000, executor = SerialEx())
    thermalise!(r_thr; steps = 1_000, executor = ThreadedEx())
    obs_ser = (FreeEnergyDerivative(s), ParameterDerivative(s, ThermodynamicEnergy(s)))
    obs_thr = (FreeEnergyDerivative(s), ParameterDerivative(s, ThermodynamicEnergy(s)))
    measure!(r_ser, obs_ser; steps = 4_000, every = 10, executor = SerialEx())
    measure!(r_thr, obs_thr; steps = 4_000, every = 10, executor = ThreadedEx())
    @test estimate(obs_ser[1]) == estimate(obs_thr[1])
    @test estimate(obs_ser[2]) == estimate(obs_thr[2])
    @test replica_error(obs_ser[1]) == replica_error(obs_thr[1])
    @test sample_count(obs_ser[1]) == sample_count(obs_ser[2]) == 800

    # state_io round-trip
    buf = IOBuffer()
    write_state(buf, s, moves, obs_ser)
    seekstart(buf)
    obs_in = (FreeEnergyDerivative(s), ParameterDerivative(s, ThermodynamicEnergy(s)))
    read_observables!(buf, obs_in)
    @test estimate(obs_in[1]) == estimate(obs_ser[1])
    @test estimate(obs_in[2]) == estimate(obs_ser[2])
end
