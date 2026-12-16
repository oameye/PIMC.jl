# Generate the versioned exact finite-M reference dataset (`v1.tsv`, #14 flagship 1).
#
# Every value is computed directly by the exact finite-M helpers under `test/helpers/`,
# never reimplemented here. Re-run from the repository root with:
#
#   julia --project=. benchmark/reference_dataset/generate.jl
using PathIntegralMonteCarlo
include(joinpath(@__DIR__, "..", "..", "test", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "..", "test", "helpers", "transfer_matrix.jl"))
include(joinpath(@__DIR__, "..", "..", "test", "helpers", "contact.jl"))
include(joinpath(@__DIR__, "..", "..", "test", "helpers", "lieb_liniger.jl"))
include(joinpath(@__DIR__, "..", "..", "test", "helpers", "hard_rods.jl"))
include(joinpath(@__DIR__, "..", "..", "test", "helpers", "inverse_square.jl"))
include(joinpath(@__DIR__, "..", "..", "test", "helpers", "worm_references.jl"))
include(joinpath(@__DIR__, "..", "..", "test", "helpers", "density_itcf.jl"))

function richardson_derivative(f, x::Float64, h::Float64)
    d1 = (f(x + h) - f(x - h)) / (2h)
    d2 = (f(x + h / 2) - f(x - h / 2)) / h
    return (4 * d2 - d1) / 3
end

const SCHEMA_VERSION = 1

struct RefEntry
    id::String
    system::String
    dim::Int
    ensemble::String
    action::String
    potential::String
    interaction::String
    N::Int
    M::Int
    beta::Float64
    L::Float64
    lambda::Float64
    params::String
    observable::String
    exact::Float64
    precision::String
    helper::String
end

function build_dataset()
    entries = RefEntry[]
    add!(args...) = push!(entries, RefEntry(args...))

    # 1. Ideal trapped bosons (canonical, primitive, 1D/2D/3D)
    for (dim, N, M, β) in ((1, 3, 12, 1.5), (2, 4, 16, 1.5), (3, 3, 10, 1.0))
        E, fracs = trapped_bosons(β, M, dim, N)
        tag = "ideal_trap_$(dim)d_N$(N)_M$(M)"
        add!("$(tag)_energy", "ideal_harmonic_trap", dim, "canonical", "primitive", "HarmonicTrap(1.0)", "NoInteraction", N, M, β, 0.0, 0.5, "omega=1.0", "energy", E, "1e-14", "trapped_bosons")
        add!("$(tag)_exchange", "ideal_harmonic_trap", dim, "canonical", "primitive", "HarmonicTrap(1.0)", "NoInteraction", N, M, β, 0.0, 0.5, "omega=1.0", "exchange_fraction", 1 - fracs[1], "1e-14", "trapped_bosons")
        if dim == 2
            rhos, _, _ = trapped_bosons_rotation(β, M, dim, N)
            add!("$(tag)_rot_sf", "ideal_harmonic_trap", dim, "canonical", "primitive", "HarmonicTrap(1.0)", "NoInteraction", N, M, β, 0.0, 0.5, "omega=1.0", "rotational_superfluid_fraction", rhos, "1e-14", "trapped_bosons_rotation")
        end
    end

    # 2. Interacting harmonic bosons (canonical, primitive, 2D/3D)
    for (dim, N, M, β, κ) in ((2, 2, 10, 1.0, 2.0), (2, 3, 12, 1.0, 1.0), (3, 3, 8, 1.0, 0.5))
        E, r2, exch, _ = pair_bosons(β, M, dim, N; κ)
        tag = "harmonic_pair_$(dim)d_N$(N)_M$(M)_k$(κ)"
        add!("$(tag)_energy", "interacting_harmonic_trap", dim, "canonical", "primitive", "HarmonicTrap(1.0)", "HarmonicInteraction($κ)", N, M, β, 0.0, 0.5, "omega=1.0,kappa=$κ", "energy", E, "1e-14", "pair_bosons")
        add!("$(tag)_r2", "interacting_harmonic_trap", dim, "canonical", "primitive", "HarmonicTrap(1.0)", "HarmonicInteraction($κ)", N, M, β, 0.0, 0.5, "omega=1.0,kappa=$κ", "pair_r2", r2, "1e-14", "pair_bosons")
        add!("$(tag)_dF_dkappa", "interacting_harmonic_trap", dim, "canonical", "primitive", "HarmonicTrap(1.0)", "HarmonicInteraction($κ)", N, M, β, 0.0, 0.5, "omega=1.0,kappa=$κ", "free_energy_derivative", 0.25 * N * (N - 1) * r2, "1e-14", "pair_bosons")
        add!("$(tag)_exchange", "interacting_harmonic_trap", dim, "canonical", "primitive", "HarmonicTrap(1.0)", "HarmonicInteraction($κ)", N, M, β, 0.0, 0.5, "omega=1.0,kappa=$κ", "exchange_fraction", exch, "1e-14", "pair_bosons")
        if dim == 2 && N == 2
            rhos, _, _ = trapped_pair_rotation(β, M, κ)
            add!("$(tag)_rot_sf", "interacting_harmonic_trap", dim, "canonical", "primitive", "HarmonicTrap(1.0)", "HarmonicInteraction($κ)", N, M, β, 0.0, 0.5, "omega=1.0,kappa=$κ", "rotational_superfluid_fraction", rhos, "1e-14", "trapped_pair_rotation")
        end
    end

    # 3. Grand-canonical ideal & interacting harmonic trap (primitive)
    for (dim, M, β, μ, cap, κ) in ((1, 8, 1.0, 0.8, 12, 0.0), (2, 24, 1.0, -0.3, 30, 0.3), (2, 10, 1.0, 1.2, 16, 0.5))
        if κ == 0.0
            τ = β / M
            Z, El = ideal_boson_ladder(k -> exp(dim * mode_lnz(periodic(k * M), τ, 1.0)), k -> dim * k * mode_energy(periodic(k * M), τ, 1.0, k * M), cap)
            int_s = "NoInteraction"
            hlp = "ideal_boson_ladder+grand_canonical_moments"
        else
            Z, El = pair_ladder(β, M, dim, cap; κ)
            int_s = "HarmonicInteraction($κ)"
            hlp = "pair_ladder+grand_canonical_moments"
        end
        gc = grand_canonical_moments(Z, El, β, μ; V = 1.0)
        tag = "gc_trap_$(dim)d_M$(M)_k$(κ)_mu$(μ)"
        add!("$(tag)_energy", "grand_canonical_harmonic_trap", dim, "grand_canonical", "primitive", "HarmonicTrap(1.0)", int_s, 0, M, β, 0.0, 0.5, "omega=1.0,kappa=$κ,mu=$μ,capacity=$cap", "energy", gc.energy, "1e-13", hlp)
        add!("$(tag)_N", "grand_canonical_harmonic_trap", dim, "grand_canonical", "primitive", "HarmonicTrap(1.0)", int_s, 0, M, β, 0.0, 0.5, "omega=1.0,kappa=$κ,mu=$μ,capacity=$cap", "particle_number", gc.N, "1e-13", hlp)
        add!("$(tag)_dN2", "grand_canonical_harmonic_trap", dim, "grand_canonical", "primitive", "HarmonicTrap(1.0)", int_s, 0, M, β, 0.0, 0.5, "omega=1.0,kappa=$κ,mu=$μ,capacity=$cap", "particle_variance", gc.variance, "1e-13", hlp)
    end

    # 4. Periodic ideal Bose gas (canonical & grand canonical, 1D/2D/3D)
    for (dim, N, M, β, L) in ((1, 4, 16, 2.0, 4.0), (2, 4, 16, 2.0, 3.0), (3, 4, 16, 2.0, 3.0))
        E, fracs = free_bosons(β, L, 0.5, dim, N)
        W2, _ = free_boson_winding(β, L, 0.5, dim, N)
        rhos = L^2 * W2 / (2 * dim * 0.5 * β * N)
        tag = "free_box_$(dim)d_N$(N)_L$(L)"
        add!("$(tag)_energy", "periodic_ideal_bosons", dim, "canonical", "primitive", "NoPotential", "NoInteraction", N, M, β, L, 0.5, "periodic=true", "energy", E, "1e-14", "free_bosons")
        add!("$(tag)_exchange", "periodic_ideal_bosons", dim, "canonical", "primitive", "NoPotential", "NoInteraction", N, M, β, L, 0.5, "periodic=true", "exchange_fraction", 1 - fracs[1], "1e-14", "free_bosons")
        add!("$(tag)_rhos", "periodic_ideal_bosons", dim, "canonical", "primitive", "NoPotential", "NoInteraction", N, M, β, L, 0.5, "periodic=true", "superfluid_fraction", rhos, "1e-14", "free_boson_winding")
        G = free_greens_function(β, M, L, 0.5, dim, N; mbar = 4, nmax = 1)
        add!("$(tag)_G_k0", "periodic_ideal_bosons", dim, "canonical", "primitive", "NoPotential", "NoInteraction", N, M, β, L, 0.5, "periodic=true,mbar=4", "greens_function_k0", G[1, 1], "1e-14", "free_greens_function")
        add!("$(tag)_G_k1_g1", "periodic_ideal_bosons", dim, "canonical", "primitive", "NoPotential", "NoInteraction", N, M, β, L, 0.5, "periodic=true,mbar=4,gap=1", "greens_function_k1", G[2, 1], "1e-14", "free_greens_function")
        q1 = dim == 1 ? (1,) : (dim == 2 ? (1, 0) : (1, 0, 0))
        S_q1 = exact_canonical_boson_F(q1, 0.0, N, β, L, 0.5)
        F_q1_half = exact_canonical_boson_F(q1, β / 2, N, β, L, 0.5)
        add!("$(tag)_S_q1", "periodic_ideal_bosons", dim, "canonical", "primitive", "NoPotential", "NoInteraction", N, M, β, L, 0.5, "periodic=true,n=1", "structure_factor_q1", S_q1, "1e-14", "exact_canonical_boson_F")
        add!("$(tag)_F_q1_halfbeta", "periodic_ideal_bosons", dim, "canonical", "primitive", "NoPotential", "NoInteraction", N, M, β, L, 0.5, "periodic=true,n=1,t=beta/2", "density_itcf_q1_halfbeta", F_q1_half, "1e-14", "exact_canonical_boson_F")
    end
    let dim = 3, M = 24, β = 2.0, L = 3.0, μ = -0.1, cap = 60
        Z, El = ideal_boson_ladder(k -> free_cycle(k, β, L, 0.5).z^dim, k -> dim * free_cycle(k, β, L, 0.5).energy, cap)
        gc = grand_canonical_moments(Z, El, β, μ; V = L^dim)
        tag = "gc_free_box_3d_L3_mu-0.1"
        add!("$(tag)_energy", "periodic_ideal_bosons", dim, "grand_canonical", "primitive", "NoPotential", "NoInteraction", 0, M, β, L, 0.5, "mu=$μ,capacity=$cap", "energy", gc.energy, "1e-12", "free_cycle+grand_canonical_moments")
        add!("$(tag)_N", "periodic_ideal_bosons", dim, "grand_canonical", "primitive", "NoPotential", "NoInteraction", 0, M, β, L, 0.5, "mu=$μ,capacity=$cap", "particle_number", gc.N, "1e-12", "free_cycle+grand_canonical_moments")
        add!("$(tag)_kappaT", "periodic_ideal_bosons", dim, "grand_canonical", "primitive", "NoPotential", "NoInteraction", 0, M, β, L, 0.5, "mu=$μ,capacity=$cap", "compressibility", gc.compressibility, "1e-12", "free_cycle+grand_canonical_moments")
        S_q1 = exact_grand_canonical_boson_F((1, 0, 0), 0.0, μ, cap, β, L, 0.5)
        F_q1_half = exact_grand_canonical_boson_F((1, 0, 0), β / 2, μ, cap, β, L, 0.5)
        add!("$(tag)_S_q1", "periodic_ideal_bosons", dim, "grand_canonical", "primitive", "NoPotential", "NoInteraction", 0, M, β, L, 0.5, "mu=$μ,capacity=$cap,n=1", "structure_factor_q1", S_q1, "1e-12", "exact_grand_canonical_boson_F")
        add!("$(tag)_F_q1_halfbeta", "periodic_ideal_bosons", dim, "grand_canonical", "primitive", "NoPotential", "NoInteraction", 0, M, β, L, 0.5, "mu=$μ,capacity=$cap,n=1,t=beta/2", "density_itcf_q1_halfbeta", F_q1_half, "1e-12", "exact_grand_canonical_boson_F")
    end

    # 5. Standing waves (1D transfer matrix, primitive & Takahashi-Imada)
    for (act_name, act) in (("primitive", Primitive()), ("takahashi_imada", TakahashiImada()))
        V = StandingWaves([4.0 => [π]])
        L, β, M = 4.0, 2.0, 16
        tm = transfer_matrix(V, L, 0.5, β / M, M; n = 128, dim = 1, action = act)
        tag = "standing_waves_1d_$(act_name)_M$(M)"
        add!("$(tag)_energy", "standing_waves_1d", 1, "canonical", act_name, "StandingWaves([4.0=>[pi]])", "NoInteraction", 1, M, β, L, 0.5, "V0=4.0,k=pi", "energy", tm.energy, "1e-10", "transfer_matrix")
    end

    # 6. Takahashi-Imada interacting harmonic trap (2D canonical)
    for (N, M, β, κ) in ((2, 8, 1.0, 1.5), (3, 8, 1.0, 1.0))
        E, fracs = ti_pair_bosons(β, M, 2, N; κ)
        tag = "ti_harmonic_pair_2d_N$(N)_M$(M)_k$(κ)"
        add!("$(tag)_energy", "takahashi_imada_harmonic_pair", 2, "canonical", "takahashi_imada", "HarmonicTrap(1.0)", "HarmonicInteraction($κ)", N, M, β, 0.0, 0.5, "omega=1.0,kappa=$κ", "energy", E, "1e-14", "ti_pair_bosons")
        add!("$(tag)_exchange", "takahashi_imada_harmonic_pair", 2, "canonical", "takahashi_imada", "HarmonicTrap(1.0)", "HarmonicInteraction($κ)", N, M, β, 0.0, 0.5, "omega=1.0,kappa=$κ", "exchange_fraction", 1 - fracs[1], "1e-14", "ti_pair_bosons")
        dF_ti = richardson_derivative(k -> -log(ti_pair_ladder(β, M, 2, N; κ = k)[1][N + 1]) / β, κ, 1.0e-4)
        add!("$(tag)_dF_dkappa", "takahashi_imada_harmonic_pair", 2, "canonical", "takahashi_imada", "HarmonicTrap(1.0)", "HarmonicInteraction($κ)", N, M, β, 0.0, 0.5, "omega=1.0,kappa=$κ", "free_energy_derivative", dF_ti, "1e-11", "ti_pair_ladder")
        if N == 2
            r2 = ti_pair_r2(β, M, 2; κ, bosons = true)
            add!("$(tag)_r2", "takahashi_imada_harmonic_pair", 2, "canonical", "takahashi_imada", "HarmonicTrap(1.0)", "HarmonicInteraction($κ)", N, M, β, 0.0, 0.5, "omega=1.0,kappa=$κ", "pair_r2", r2, "1e-14", "ti_pair_r2")
        end
    end

    # 7. Chin 4th-order interacting harmonic trap (2D canonical)
    for (N, M, β, α, κ) in ((2, 8, 1.0, 0.0, 1.5), (3, 8, 1.0, 0.12, 1.0))
        E, fracs = chin_pair_bosons(β, M, 2, N, α; κ)
        tag = "chin_harmonic_pair_2d_N$(N)_M$(M)_a$(α)_k$(κ)"
        add!("$(tag)_energy", "chin_harmonic_pair", 2, "canonical", "chin", "HarmonicTrap(1.0)", "HarmonicInteraction($κ)", N, M, β, 0.0, 0.5, "omega=1.0,alpha=$α,kappa=$κ", "energy", E, "1e-14", "chin_pair_bosons")
        add!("$(tag)_exchange", "chin_harmonic_pair", 2, "canonical", "chin", "HarmonicTrap(1.0)", "HarmonicInteraction($κ)", N, M, β, 0.0, 0.5, "omega=1.0,alpha=$α,kappa=$κ", "exchange_fraction", 1 - fracs[1], "1e-14", "chin_pair_bosons")
        dF_chin = richardson_derivative(k -> -log(chin_pair_ladder(β, M, 2, N, α; κ = k)[1][N + 1]) / β, κ, 1.0e-4)
        add!("$(tag)_dF_dkappa", "chin_harmonic_pair", 2, "canonical", "chin", "HarmonicTrap(1.0)", "HarmonicInteraction($κ)", N, M, β, 0.0, 0.5, "omega=1.0,alpha=$α,kappa=$κ", "free_energy_derivative", dF_chin, "1e-11", "chin_pair_ladder")
        if N == 2
            r2 = chin_pair_r2(β, M, 2, α; κ, bosons = true)
            add!("$(tag)_r2", "chin_harmonic_pair", 2, "canonical", "chin", "HarmonicTrap(1.0)", "HarmonicInteraction($κ)", N, M, β, 0.0, 0.5, "omega=1.0,alpha=$α,kappa=$κ", "pair_r2", r2, "1e-14", "chin_pair_r2")
        end
    end

    # 8. 1D Lieb-Liniger pair (ring continuum Bethe ansatz + trapped finite-M)
    for (g, β, L) in ((1.0, 2.0, 4.0), (4.0, 2.0, 4.0))
        E = ring_pair(g, β, L; λ = 0.5).energy
        dF_dg = richardson_derivative(gv -> -log(ring_pair(gv, β, L; λ = 0.5).Z) / β, g, 1.0e-4)
        add!("ll_ring_N2_g$(g)_L$(L)_energy", "lieb_liniger_ring", 1, "canonical", "continuum", "NoPotential", "LiebLinigerInteraction($g)", 2, 0, β, L, 0.5, "g=$g", "energy", E, "1e-10", "ring_pair")
        add!("ll_ring_N2_g$(g)_L$(L)_dF_dg", "lieb_liniger_ring", 1, "canonical", "continuum", "NoPotential", "LiebLinigerInteraction($g)", 2, 0, β, L, 0.5, "g=$g", "free_energy_derivative", dF_dg, "1e-9", "ring_pair")
    end
    for (g, M, β) in ((2.0, 8, 1.0), (5.0, 8, 1.0))
        res = trapped_pair(g, β, M; n = 161, X = 6.0, bosons = true)
        tag = "ll_trap_N2_M$(M)_g$(g)"
        add!("$(tag)_energy", "lieb_liniger_trap", 1, "canonical", "pair_product", "HarmonicTrap(1.0)", "LiebLinigerInteraction($g)", 2, M, β, 0.0, 0.5, "omega=1.0,g=$g", "energy", res.energy, "1e-8", "trapped_pair")
        add!("$(tag)_exchange", "lieb_liniger_trap", 1, "canonical", "pair_product", "HarmonicTrap(1.0)", "LiebLinigerInteraction($g)", 2, M, β, 0.0, 0.5, "omega=1.0,g=$g", "exchange_fraction", res.exchange, "1e-8", "trapped_pair")
    end

    # 9. 1D hard rods on a ring (continuum Bethe ansatz, M = 0)
    for (a, β, L) in ((0.2, 2.0, 4.0), (0.4, 2.0, 4.0))
        E = hard_rod_pair(a, β, L; λ = 0.5).energy
        exch = hard_rod_pair_exchange(a, β, L; λ = 0.5)
        tag = "hard_rod_ring_N2_a$(a)_L$(L)"
        add!("$(tag)_energy", "hard_rods_ring", 1, "canonical", "continuum", "NoPotential", "HardRodInteraction($a)", 2, 0, β, L, 0.5, "a=$a", "energy", E, "1e-10", "hard_rod_pair")
        add!("$(tag)_exchange", "hard_rods_ring", 1, "canonical", "continuum", "NoPotential", "HardRodInteraction($a)", 2, 0, β, L, 0.5, "a=$a", "exchange_fraction", exch, "1e-10", "hard_rod_pair_exchange")
    end
    let N = 4, a = 0.2, β = 2.0, L = 6.0
        E = hard_rod_ring_energy(N, a, β, L; λ = 0.5, window = 30)
        add!("hard_rod_ring_N4_a0.2_L6_energy", "hard_rods_ring", 1, "canonical", "continuum", "NoPotential", "HardRodInteraction($a)", N, 0, β, L, 0.5, "a=$a", "energy", E, "1e-10", "hard_rod_ring_energy")
    end

    # 10. Inverse-square (Calogero) pair in a harmonic trap (1D/2D/3D)
    for (dim, g, M, β) in ((1, 2.0, 8, 1.0), (2, 1.5, 8, 1.0), (3, 1.5, 8, 1.0))
        res = trapped_inverse_square_pair(g, β, M, dim; bosons = true)
        tag = "calogero_trap_$(dim)d_N2_M$(M)_g$(g)"
        add!("$(tag)_energy", "inverse_square_trap", dim, "canonical", "pair_product", "HarmonicTrap(1.0)", "InverseSquareInteraction($g)", 2, M, β, 0.0, 0.5, "omega=1.0,g=$g", "energy", res.energy, "1e-10", "trapped_inverse_square_pair")
        add!("$(tag)_exchange", "inverse_square_trap", dim, "canonical", "pair_product", "HarmonicTrap(1.0)", "InverseSquareInteraction($g)", 2, M, β, 0.0, 0.5, "omega=1.0,g=$g", "exchange_fraction", res.exchange, "1e-10", "trapped_inverse_square_pair")
    end

    # 11. 2D exact contact pair in a harmonic trap (continuum limit, M = 0)
    for (g0, β) in ((0.5, 1.0), (1.5, 1.5))
        E = exact_contact_energy(β, g0; bosons = true)
        exch = exact_contact_exchange(β, g0)
        lna = -2π / g0
        dF_dlna = richardson_derivative(la -> -log(contact_relative_sums(β, -2π / la)[1]) / β, lna, 1.0e-4)
        tag = "contact_trap_2d_N2_g$(g0)_b$(β)"
        add!("$(tag)_energy", "contact_2d_trap", 2, "canonical", "continuum", "HarmonicTrap(1.0)", "ContactInteraction($g0)", 2, 0, β, 0.0, 0.5, "omega=1.0,g0=$g0", "energy", E, "1e-8", "exact_contact_energy")
        add!("$(tag)_exchange", "contact_2d_trap", 2, "canonical", "continuum", "HarmonicTrap(1.0)", "ContactInteraction($g0)", 2, 0, β, 0.0, 0.5, "omega=1.0,g0=$g0", "exchange_fraction", exch, "1e-8", "exact_contact_exchange")
        add!("$(tag)_dF_dlna", "contact_2d_trap", 2, "canonical", "continuum", "HarmonicTrap(1.0)", "ContactInteraction($g0)", 2, 0, β, 0.0, 0.5, "omega=1.0,g0=$g0", "free_energy_derivative", dF_dlna, "1e-8", "contact_relative_sums")
    end

    return entries
end

function write_dataset(path::AbstractString, entries::Vector{RefEntry})
    open(path, "w") do io
        println(io, "# PathIntegralMonteCarlo.jl exact finite-M reference dataset")
        println(io, "# schema_version=", SCHEMA_VERSION)
        println(io, "# generated_by=benchmark/reference_dataset/generate.jl")
        println(io, join(("id", "system", "dim", "ensemble", "action", "potential", "interaction", "N", "M", "beta", "L", "lambda", "params", "observable", "exact", "precision", "helper"), '\t'))
        for e in entries
            println(io, join((e.id, e.system, e.dim, e.ensemble, e.action, e.potential, e.interaction, e.N, e.M, e.beta, e.L, e.lambda, e.params, e.observable, repr(e.exact), e.precision, e.helper), '\t'))
        end
    end
    return nothing
end

function main()
    out = isempty(ARGS) ? joinpath(@__DIR__, "v1.tsv") : ARGS[1]
    entries = build_dataset()
    write_dataset(out, entries)
    systems = length(unique(e.system for e in entries))
    println("Wrote ", length(entries), " entries across ", systems, " systems to ", out)
    return nothing
end

main()
