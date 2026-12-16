#!/usr/bin/env julia
# Reusable GPU benchmark runner for PathIntegralMonteCarlo.jl (#144).
# Compares `KernelEx` (1-thread-per-chain vs workgroup/warp-per-chain, cached vs uncached/CellList)
# against `ThreadedEx` across particle counts N = 8, 32, 64, 128, 256, 512.
#
# Usage (on a GPU node with CUDA.jl in the active environment):
#   julia --project=. --threads=8 benchmark/gpu_benchmark.jl
#   julia --project=. --threads=8 benchmark/gpu_benchmark.jl --Ns=32,64,128,256,512 --lanes=1,16,32 --verify
#   julia --project=. --threads=8 benchmark/gpu_benchmark.jl --include-cached --R=16384 --R-warp=1024

using Adapt
using KernelAbstractions
using PathIntegralMonteCarlo
using PathIntegralMonteCarlo: ChainFirst, ChainLast, Chains, HostLoop, chain, nchains
using Printf

# Load CUDA if available in the active environment; otherwise fall back to KernelAbstractions.CPU().
if Base.find_package("CUDA") !== nothing
    using CUDA
end
const HAS_CUDA = @isdefined(CUDA) && CUDA.functional()

function parse_args(args)
    opts = Dict{String, String}(
        "models" => "harmonic,contact",
        "Ns" => "8,32,64,128,256,512",
        "M" => "16",
        "lanes" => "1,32",
        "R" => "16384",
        "R-warp" => "1024",
        "therm" => "400",
        "steps" => "2000",
        "every" => "20",
        "layout" => "last",
        "include-cached" => "false",
        "verify" => "false",
        "skip-cpu" => "false",
        "backend" => "auto",
    )
    for a in args
        if startswith(a, "--")
            kv = split(a[3:end], "="; limit = 2)
            if length(kv) == 2
                opts[kv[1]] = kv[2]
            else
                opts[kv[1]] = "true"
            end
        end
    end
    return opts
end

function make_system(model::String, N::Int, M::Int; cache_pairs::Bool, seed::Int = 42)
    if model == "harmonic"
        return System(
            HarmonicTrap(1.0), HarmonicInteraction(1.0);
            N, M, β = 1.0, λ = 0.5, L = 16.0, dim = 2, seed, initial_extent = 2.0, cache_pairs,
        )
    elseif model == "contact"
        L = sqrt(N / 0.05)
        return System(
            NoPotential(), ContactInteraction(0.5; rmax = 1.5);
            N, M, β = 1.0, λ = 0.5, L, dim = 2, seed, cache_pairs,
        )
    else
        throw(ArgumentError("unknown model: $model (expected harmonic or contact)"))
    end
end

function bytes_per_chain(s::System, ex::KernelEx)
    r = Replicas(s, canonical_moves(s); count = 2, executor = ex)
    b = Chains(r, (ThermodynamicEnergy(s),), ex)
    return Base.summarysize(b) / 2
end

function run_cpu_benchmark(model::String, N::Int, M::Int; cache_pairs::Bool, therm::Int, steps::Int, every::Int)
    nt = Threads.nthreads()
    s = make_system(model, N, M; cache_pairs, seed = 100 + N)
    ex = ThreadedEx()
    # Warmup compilation on a tiny run
    r_w = Replicas(s, canonical_moves(s); count = nt, executor = ex)
    thermalise!(r_w; steps = 20, executor = ex)
    measure!(r_w, (ThermodynamicEnergy(s),); steps = 40, every, executor = ex)

    r = Replicas(s, canonical_moves(s); count = nt, executor = ex)
    thermalise!(r; steps = therm, executor = ex)
    obs = (ThermodynamicEnergy(s),)
    t0 = time_ns()
    measure!(r, obs; steps, every, executor = ex)
    elapsed = (time_ns() - t0) * 1.0e-9
    e = estimate(obs[1])
    total_steps = nt * steps
    return (;
        R = nt,
        W = 1,
        cache_pairs,
        mem_kb = Base.summarysize(s) / 1024.0,
        steps_per_s = total_steps / elapsed,
        ns_per_cstep = elapsed * 1.0e9 / total_steps,
        ns_per_bead_step = elapsed * 1.0e9 / (total_steps * N * M),
        eff_per_s = e.effective_samples / elapsed,
        energy = e.mean,
        err = max(e.error, replica_error(obs[1])),
        elapsed,
    )
end

function run_gpu_benchmark(backend, model::String, N::Int, M::Int; layout, W::Int, R::Int, cache_pairs::Bool, therm::Int, steps::Int, every::Int)
    s = make_system(model, N, M; cache_pairs, seed = 200 + N)
    ex = KernelEx(backend; layout, lanes_per_chain = W)
    mem_kb = bytes_per_chain(s, ex) / 1024.0

    # Warmup compilation on small batch
    r_w = Replicas(s, canonical_moves(s); count = min(R, 8), executor = ex)
    thermalise!(r_w; steps = 10, executor = ex)
    measure!(r_w, (ThermodynamicEnergy(s),); steps = every, every, executor = ex)

    # Timed run
    r = Replicas(s, canonical_moves(s); count = R, executor = ex)
    thermalise!(r; steps = therm, executor = ex)
    obs = (ThermodynamicEnergy(s),)
    t0 = time_ns()
    measure!(r, obs; steps, every, executor = ex)
    elapsed = (time_ns() - t0) * 1.0e-9
    e = estimate(obs[1])
    total_steps = R * steps
    return (;
        R,
        W,
        cache_pairs,
        mem_kb,
        steps_per_s = total_steps / elapsed,
        ns_per_cstep = elapsed * 1.0e9 / total_steps,
        ns_per_bead_step = elapsed * 1.0e9 / (total_steps * N * M),
        eff_per_s = e.effective_samples / elapsed,
        energy = e.mean,
        err = max(e.error, replica_error(obs[1])),
        elapsed,
    )
end

function run_verification(backend, models, Ns, M::Int, layout, W::Int)
    println("\n=== Numerical Verification: HostLoop vs 1-thread vs $(W)-lane workgroup (R = 16, cache_pairs = false) ===")
    @printf(
        "%-10s %4s  %16s  %16s  %16s  %10s  %10s  %10s\n",
        "Model", "N", "E_host", "E_1t", "E_warp", "rel(1t,W)", "rel(H,W)", "max|dr|"
    )
    println("-"^104)
    host_ex = KernelEx(HostLoop(); layout)
    gpu1_ex = KernelEx(backend; layout, lanes_per_chain = 1)
    gpuW_ex = KernelEx(backend; layout, lanes_per_chain = W)
    for model in models, N in Ns
        N > 128 && continue
        s_h = make_system(model, N, M; cache_pairs = false, seed = 500 + N)
        s_1 = make_system(model, N, M; cache_pairs = false, seed = 500 + N)
        s_w = make_system(model, N, M; cache_pairs = false, seed = 500 + N)
        r_h = Replicas(s_h, canonical_moves(s_h); count = 16, executor = host_ex)
        r_1 = Replicas(s_1, canonical_moves(s_1); count = 16, executor = gpu1_ex)
        r_w = Replicas(s_w, canonical_moves(s_w); count = 16, executor = gpuW_ex)
        thermalise!(r_h; steps = 100, executor = host_ex)
        thermalise!(r_1; steps = 100, executor = gpu1_ex)
        thermalise!(r_w; steps = 100, executor = gpuW_ex)
        o_h = (ThermodynamicEnergy(s_h),)
        o_1 = (ThermodynamicEnergy(s_1),)
        o_w = (ThermodynamicEnergy(s_w),)
        measure!(r_h, o_h; steps = 200, every = 20, executor = host_ex)
        measure!(r_1, o_1; steps = 200, every = 20, executor = gpu1_ex)
        measure!(r_w, o_w; steps = 200, every = 20, executor = gpuW_ex)
        eh = estimate(o_h[1]).mean
        e1 = estimate(o_1[1]).mean
        ew = estimate(o_w[1]).mean
        rel_1w = abs(e1 - ew) / max(abs(e1), 1.0e-30)
        rel_hw = abs(eh - ew) / max(abs(eh), 1.0e-30)
        b_1 = Chains(r_1, (), host_ex)
        b_w = Chains(r_w, (), host_ex)
        max_dr = maximum(c -> maximum(abs.(positions(chain(b_1, c)) .- positions(chain(b_w, c)))), 1:nchains(b_1))
        @printf(
            "%-10s %4d  %16.8f  %16.8f  %16.8f  %10.2e  %10.2e  %10.2e\n",
            model, N, eh, e1, ew, rel_1w, rel_hw, max_dr
        )
        flush(stdout)
    end
    return nothing
end

function main()
    opts = parse_args(ARGS)
    models = filter(!isempty, String.(split(opts["models"], ",")))
    Ns = parse.(Int, filter(!isempty, split(opts["Ns"], ",")))
    M = parse(Int, opts["M"])
    lanes_list = parse.(Int, filter(!isempty, split(opts["lanes"], ",")))
    R_default = parse(Int, opts["R"])
    R_warp_default = parse(Int, opts["R-warp"])
    therm = parse(Int, opts["therm"])
    steps = parse(Int, opts["steps"])
    every = parse(Int, opts["every"])
    layout = opts["layout"] == "first" ? ChainFirst() : ChainLast()
    include_cached = opts["include-cached"] == "true"
    do_verify = opts["verify"] == "true"
    skip_cpu = opts["skip-cpu"] == "true"

    backend_opt = opts["backend"]
    use_cuda = if backend_opt == "cuda"
        HAS_CUDA || error("requested --backend=cuda but CUDA is not functional (@isdefined(CUDA)=$(@isdefined(CUDA)))")
        true
    elseif backend_opt == "cpu"
        false
    else
        HAS_CUDA
    end
    backend = use_cuda ? CUDABackend() : KernelAbstractions.CPU()
    dev_name = use_cuda ? CUDA.name(CUDA.device()) : "KernelAbstractions.CPU()"
    println("PathIntegralMonteCarlo.jl GPU Benchmark Runner")
    println("  Backend:     $dev_name (Julia $(VERSION), CPU threads = $(Threads.nthreads()))")
    println("  Models:      $(join(models, ", "))")
    println("  Ns:          $(join(Ns, ", ")) (M = $M, dim = 2)")
    println("  Lanes/chain: $(join(lanes_list, ", "))")
    println("  Layout:      $(typeof(layout)), therm = $therm, steps = $steps, every = $every")

    if do_verify
        W_ver = maximum(lanes_list)
        W_ver > 1 && run_verification(backend, models, Ns, M, layout, W_ver)
    end

    for model in models
        println("\n=== Model: $model (M = $M, dim = 2) ===")
        @printf(
            "%-18s %4s %6s %3s %6s %9s %12s %11s %12s %10s %10s  %s\n",
            "Mode", "N", "R", "W", "cached", "mem/ch(KB)", "steps/s", "ns/cstep", "ns/bead-st", "eff/s", "vs CPU", "Energy"
        )
        println("-"^126)

        for N in Ns
            cpu_res = nothing
            if !skip_cpu
                # Scale CPU steps down at very large N so runtime stays reasonable
                cpu_steps = N >= 256 ? max(every * 10, steps ÷ 4) : steps
                cpu_therm = N >= 256 ? max(50, therm ÷ 4) : therm
                cpu_res = run_cpu_benchmark(model, N, M; cache_pairs = false, therm = cpu_therm, steps = cpu_steps, every)
                @printf(
                    "%-18s %4d %6d %3d %6s %9.1f %12.1f %11.2f %12.4f %10.1f %10s  %.4f +/- %.4f\n",
                    "CPU $(cpu_res.R)t", N, cpu_res.R, 1, "false", cpu_res.mem_kb,
                    cpu_res.steps_per_s, cpu_res.ns_per_cstep, cpu_res.ns_per_bead_step,
                    cpu_res.eff_per_s, "1.00x", cpu_res.energy, cpu_res.err
                )
            end

            # Optional cached 1-thread-per-chain comparison (only for N <= 128 to stay within VRAM)
            if include_cached && N <= 128
                res = run_gpu_benchmark(backend, model, N, M; layout, W = 1, R = R_default, cache_pairs = true, therm, steps, every)
                sp = cpu_res === nothing ? "-" : @sprintf("%.2fx", res.steps_per_s / cpu_res.steps_per_s)
                @printf(
                    "%-18s %4d %6d %3d %6s %9.1f %12.1f %11.2f %12.4f %10.1f %10s  %.4f +/- %.4f\n",
                    "GPU 1t (cached)", N, res.R, 1, "true", res.mem_kb,
                    res.steps_per_s, res.ns_per_cstep, res.ns_per_bead_step,
                    res.eff_per_s, sp, res.energy, res.err
                )
            end

            for W in lanes_list
                R = W == 1 ? R_default : R_warp_default
                # Keep memory bounded at N = 512 on smaller GPUs
                if W == 1 && N >= 512 && R > 8192
                    R = 8192
                end
                label = W == 1 ? "GPU 1t (uncached)" : "GPU $(W)w (uncached)"
                res = run_gpu_benchmark(backend, model, N, M; layout, W, R, cache_pairs = false, therm, steps, every)
                sp = cpu_res === nothing ? "-" : @sprintf("%.2fx", res.steps_per_s / cpu_res.steps_per_s)
                @printf(
                    "%-18s %4d %6d %3d %6s %9.1f %12.1f %11.2f %12.4f %10.1f %10s  %.4f +/- %.4f\n",
                    label, N, res.R, W, "false", res.mem_kb,
                    res.steps_per_s, res.ns_per_cstep, res.ns_per_bead_step,
                    res.eff_per_s, sp, res.energy, res.err
                )
                flush(stdout)
            end
            println()
        end
    end
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
