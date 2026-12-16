# Carlo.jl weak-dependency extension (PIMCCarloExt, ADR 0007): missing-extension error,
# parameter validation, exact finite-M two-boson trap energy and exchange probability,
# jackknife superfluid fraction evaluable, and bit-identical checkpoint round-trip.
using Carlo
using Carlo.JobTools
using Carlo.ResultTools
using PathIntegralMonteCarlo
using Random: Xoshiro
using Test

include(joinpath(@__DIR__, "..", "helpers", "references.jl"))

@testset "Missing extension without Carlo" begin
    code = """
    using PathIntegralMonteCarlo, Test
    @test_throws ArgumentError carlo_mc()
    """
    cmd = `$(Base.julia_cmd()) --project=$(Base.active_project()) --startup-file=no -e $code`
    @test success(cmd)
end

@testset "Boundary checks" begin
    MC = carlo_mc()
    @test MC <: Carlo.AbstractMC
    ctx = Carlo.MCContext{Xoshiro}(Dict(:binsize => 10, :thermalization => 5, :seed => 7))

    mc_uninit = MC(Dict(:β => 1.0, :L => 16.0, :M => 8))
    @test_throws ArgumentError Carlo.sweep!(mc_uninit, ctx)
    @test_throws ArgumentError Carlo.measure!(mc_uninit, ctx)

    for bad in (
            Dict(:L => 16.0, :M => 8),
            Dict(:β => 1.0, :M => 8),
            Dict(:β => 1.0, :L => 16.0, :M => 8, :potential => "unknown"),
            Dict(:β => 1.0, :L => 16.0, :M => 8, :interaction => "unknown"),
            Dict(:β => 1.0, :L => 16.0, :M => 8, :action => "unknown"),
            Dict(:β => 1.0, :L => 16.0, :M => 8, :ensemble => "unknown"),
            Dict(:β => 1.0, :L => 16.0, :M => 8, :moves => "unknown"),
            Dict(:β => 1.0, :L => 16.0, :M => 8, :steps_per_sweep => 0),
        )
        mc = MC(bad)
        @test_throws ArgumentError Carlo.init!(mc, ctx, bad)
    end
end

@testset "Bit-identical checkpoint round-trip" begin
    MC = carlo_mc()

    function step_pair!(mc, ctx, n::Int)
        for _ in 1:n
            Carlo.sweep!(mc, ctx)
            ctx.sweeps += 1
            Carlo.is_thermalized(ctx) && Carlo.measure!(mc, ctx)
        end
        return nothing
    end

    function dump_bytes(mc)
        mktempdir() do dir
            path = joinpath(dir, "state.h5")
            Carlo.HDF5.h5open(path, "w") do f
                Carlo.write_checkpoint(mc, Carlo.HDF5.create_group(f, "sim"))
            end
            return Carlo.HDF5.h5open(path, "r") do f
                return (read(f["sim"]["pimc_state"]), read(f["sim"]["settled"]))
            end
        end
    end

    # Test resume both mid-thermalisation (sweep 15 < 30) and mid-measurement (sweep 45 > 30),
    # for both canonical and grand-canonical worm simulations.
    configs = (
        Dict{Symbol, Any}(
            :potential => "harmonic", :k => 1.0, :interaction => "harmonic", :κ => 0.5,
            :N => 2, :M => 8, :dim => 2, :β => 1.5, :L => 16.0, :initial_extent => 2.0,
            :steps_per_sweep => 16, :thermalization => 30, :binsize => 5, :seed => 123,
        ),
        Dict{Symbol, Any}(
            :potential => "harmonic", :k => 1.0, :ensemble => "grand_canonical",
            :μ => 1.2, :capacity => 12, :moves => "worm",
            :N => 2, :M => 6, :dim => 2, :β => 1.0, :L => 16.0, :initial_extent => 2.0,
            :steps_per_sweep => 12, :thermalization => 30, :binsize => 5, :seed => 456,
        ),
    )

    for params in configs, split_at in (15, 45)
        ctx1 = Carlo.MCContext{Xoshiro}(params)
        mc1 = MC(params)
        Carlo.init!(mc1, ctx1, params)

        step_pair!(mc1, ctx1, split_at)

        mktempdir() do dir
            ckpt = joinpath(dir, "checkpoint.h5")
            meas = joinpath(dir, "meas.h5")
            Carlo.HDF5.h5open(meas, "w") do f
                Carlo.write_measurements!(ctx1, f["/"])
            end
            Carlo.HDF5.h5open(ckpt, "w") do f
                Carlo.write_checkpoint(ctx1, Carlo.HDF5.create_group(f, "ctx"))
                Carlo.write_checkpoint(mc1, Carlo.HDF5.create_group(f, "sim"))
            end

            ctx2, mc2 = Carlo.HDF5.h5open(ckpt, "r") do f
                c = Carlo.read_checkpoint(Carlo.MCContext{Xoshiro}, f["ctx"])
                m = MC(params)
                Carlo.read_checkpoint!(m, f["sim"])
                return c, m
            end

            step_pair!(mc1, ctx1, 40)
            step_pair!(mc2, ctx2, 40)

            @test dump_bytes(mc1) == dump_bytes(mc2)
            @test ctx1.sweeps == ctx2.sweeps
            @test ctx1.rng == ctx2.rng
            for name in (:energy, :exchange, :winding_num, :winding_den, :z_sector)
                has1 = haskey(ctx1.measure.observables, name)
                has2 = haskey(ctx2.measure.observables, name)
                @test has1 == has2
                if has1
                    @test ctx1.measure.observables[name].bins == ctx2.measure.observables[name].bins
                    @test ctx1.measure.observables[name].current_filling == ctx2.measure.observables[name].current_filling
                end
            end
        end
    end
end

@testset "Two-boson harmonic trap exact finite-M energy and exchange" begin
    β, M, dim, L, κ = 1.5, 8, 2, 16.0, 0.5
    mktempdir() do dir
        tm = TaskMaker()
        tm.thermalization = 1_500
        tm.sweeps = 12_000
        tm.binsize = 100
        tm.steps_per_sweep = 16
        tm.potential = "harmonic"
        tm.k = 1.0
        tm.interaction = "harmonic"
        tm.κ = κ
        tm.N = 2
        tm.M = M
        tm.dim = dim
        tm.β = β
        tm.L = L
        tm.initial_extent = 2.0
        tm.seed = 2026
        task(tm)

        job = JobInfo(
            joinpath(dir, "trap"),
            carlo_mc();
            checkpoint_time = "00:10:00",
            run_time = "00:10:00",
            tasks = make_tasks(tm),
        )
        Carlo.start(Carlo.SingleScheduler, job)

        rows = ResultTools.dataframe(result_filename(job))
        @test length(rows) == 1
        row = only(rows)

        E_exact = exact_energy_2(β, M, dim; κ, bosons = true)
        P_exact = exchange_probability(β, M, dim, κ)

        E = row["energy"]
        E_per = row["energy_per_particle"]
        P = row["exchange"]
        P_jk = row["exchange_fraction"]

        @test agrees((E.val, E.err), E_exact)
        @test isapprox(E_per.val, E.val / 2; rtol = 1.0e-12)
        @test isapprox(E_per.err, E.err / 2; rtol = 1.0e-12)
        @test agrees((P.val, P.err), P_exact)
        @test isapprox(P_jk.val, P.val; rtol = 1.0e-12)
        @test isapprox(P_jk.err, P.err; rtol = 1.0e-12)
    end
end

@testset "Jackknife superfluid fraction evaluable on periodic ring" begin
    β, M, dim, L, λ, N = 2.0, 8, 1, 4.0, 0.5, 3
    mktempdir() do dir
        tm = TaskMaker()
        tm.thermalization = 1_000
        tm.sweeps = 10_000
        tm.binsize = 100
        tm.steps_per_sweep = 24
        tm.potential = "none"
        tm.interaction = "none"
        tm.N = N
        tm.M = M
        tm.dim = dim
        tm.L = L
        tm.λ = λ
        tm.β = β
        tm.seed = 77
        task(tm)

        job = JobInfo(
            joinpath(dir, "ring"),
            carlo_mc();
            checkpoint_time = "00:10:00",
            run_time = "00:10:00",
            tasks = make_tasks(tm),
        )
        Carlo.start(Carlo.SingleScheduler, job)

        row = only(ResultTools.dataframe(result_filename(job)))
        w2_exact, _ = free_boson_winding(β, L, λ, dim, N)
        ρs_exact = L^2 * w2_exact / (2 * dim * λ * β * N)
        ρs = row["superfluid_fraction"]
        @test agrees((ρs.val, ρs.err), ρs_exact)
    end
end
