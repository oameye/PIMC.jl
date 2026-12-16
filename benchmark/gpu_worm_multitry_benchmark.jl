#!/usr/bin/env julia
# GPU verification and benchmark runner for ADR 0106:
# 1. Numerical verification on GPU: HostLoop vs 1-thread vs 32-lane workgroup for
#    GrandCanonical Worm + CellList and MultiTryDisplace.
# 2. GrandCanonical Worm + CellList scaling at N = 32, 64, 128, 256, 512
#    (8t CPU vs GPU 1t vs GPU 32w).
# 3. Warp-parallel Multi-Try Metropolis (MultiTryDisplace) vs single-try Displace
#    on a dense/stiff system (3D Aziz He-4 and stiff trapped contact gas):
#    acceptance rate, tuned step size, autocorrelation time tau_int, and efficiency (eff/s).

using Adapt
using KernelAbstractions
using PathIntegralMonteCarlo
using PathIntegralMonteCarlo: ChainLast, Chains, HostLoop, chain, nchains
using Printf

if Base.find_package("CUDA") !== nothing
    using CUDA
end
const HAS_CUDA = @isdefined(CUDA) && CUDA.functional()

function make_gc_contact(N::Int, M::Int; seed::Int = 42, cache_pairs::Bool = false)
    L = sqrt(N / 0.05)
    cap = max(N + 16, round(Int, 1.5 * N))
    return System(
        NoPotential(), ContactInteraction(0.5; rmax = 1.5);
        N, M, β = 1.0, λ = 0.5, L, dim = 2,
        ensemble = GrandCanonical(0.2; capacity = cap),
        seed, cache_pairs,
    )
end

function make_gc_worm_moves(s::System)
    m = clamp(nslices(s) ÷ 4, 2, nslices(s) - 1)
    w = max(1.0, nslices(s) / 2)
    return (
        Displace(0.5),
        Reshape(m; weight = w),
        OpenClose(nslices(s) - 1; sector_weight = 1.0, weight = w),
        AdvanceRecede(m; weight = w),
        Swap(m; weight = w),
    )
end

function make_stiff_he4(N::Int, M::Int; seed::Int = 42, cache_pairs::Bool = false)
    n = 0.02198
    L = (N / n)^(1 / 3)
    U = PrimitivePairInteraction(AzizPotential(); rmax = min(4.5, L / 2))
    return System(NoPotential(), U; N, M, β = 0.5, L, dim = 3, λ = 6.0596, seed, cache_pairs)
end

function bytes_per_chain(s::System, moves, ex::KernelEx)
    r = Replicas(s, moves; count = 2, executor = ex)
    b = Chains(r, (ThermodynamicEnergy(s), ParticleNumber(s)), ex)
    return Base.summarysize(b) / 2
end

function run_verification(backend, W::Int)
    println("\n=== 1. Numerical Verification on GPU: HostLoop vs 1t vs $(W)w (R = 16, cache_pairs = false) ===")
    @printf(
        "%-22s %4s  %14s  %14s  %14s  %10s  %10s\n",
        "Workload", "N", "E_host", "E_1t", "E_warp", "rel(1t,W)", "rel(H,W)"
    )
    println("-"^98)
    host_ex = KernelEx(HostLoop(); layout = ChainLast())
    gpu1_ex = KernelEx(backend; layout = ChainLast(), lanes_per_chain = 1)
    gpuW_ex = KernelEx(backend; layout = ChainLast(), lanes_per_chain = W)

    # A. GrandCanonical Worm + Contact + CellList
    for N in (32, 64)
        s_h = make_gc_contact(N, 16; seed = 600 + N)
        s_1 = make_gc_contact(N, 16; seed = 600 + N)
        s_w = make_gc_contact(N, 16; seed = 600 + N)
        r_h = Replicas(s_h, make_gc_worm_moves(s_h); count = 16, executor = host_ex)
        r_1 = Replicas(s_1, make_gc_worm_moves(s_1); count = 16, executor = gpu1_ex)
        r_w = Replicas(s_w, make_gc_worm_moves(s_w); count = 16, executor = gpuW_ex)
        # Fixed sector_weight (no tuning) to avoid short-run settle errors while exercising all worm ops
        o_h = (ThermodynamicEnergy(s_h), ParticleNumber(s_h))
        o_1 = (ThermodynamicEnergy(s_1), ParticleNumber(s_1))
        o_w = (ThermodynamicEnergy(s_w), ParticleNumber(s_w))
        measure!(r_h, o_h; steps = 300, every = 20, executor = host_ex)
        measure!(r_1, o_1; steps = 300, every = 20, executor = gpu1_ex)
        measure!(r_w, o_w; steps = 300, every = 20, executor = gpuW_ex)
        eh, e1, ew = estimate(o_h[1]).mean, estimate(o_1[1]).mean, estimate(o_w[1]).mean
        rel_1w = abs(e1 - ew) / max(abs(e1), 1.0e-30)
        rel_hw = abs(eh - ew) / max(abs(eh), 1.0e-30)
        @printf(
            "%-22s %4d  %14.6f  %14.6f  %14.6f  %10.2e  %10.2e\n",
            "GC Worm Contact+Cell", N, eh, e1, ew, rel_1w, rel_hw
        )
        flush(stdout)
    end

    # B. MultiTryDisplace (K = 8) on 3D Aziz He-4 + CellList
    for N in (32, 64)
        s_h = make_stiff_he4(N, 16; seed = 700 + N)
        s_1 = make_stiff_he4(N, 16; seed = 700 + N)
        s_w = make_stiff_he4(N, 16; seed = 700 + N)
        mf() = (MultiTryDisplace(0.4; trials = 8), Reshape(4), Permute(4))
        r_h = Replicas(s_h, mf(); count = 16, executor = host_ex)
        r_1 = Replicas(s_1, mf(); count = 16, executor = gpu1_ex)
        r_w = Replicas(s_w, mf(); count = 16, executor = gpuW_ex)
        thermalise!(r_h; steps = 100, executor = host_ex)
        thermalise!(r_1; steps = 100, executor = gpu1_ex)
        thermalise!(r_w; steps = 100, executor = gpuW_ex)
        o_h = (ThermodynamicEnergy(s_h),)
        o_1 = (ThermodynamicEnergy(s_1),)
        o_w = (ThermodynamicEnergy(s_w),)
        measure!(r_h, o_h; steps = 200, every = 20, executor = host_ex)
        measure!(r_1, o_1; steps = 200, every = 20, executor = gpu1_ex)
        measure!(r_w, o_w; steps = 200, every = 20, executor = gpuW_ex)
        eh, e1, ew = estimate(o_h[1]).mean, estimate(o_1[1]).mean, estimate(o_w[1]).mean
        rel_1w = abs(e1 - ew) / max(abs(e1), 1.0e-30)
        rel_hw = abs(eh - ew) / max(abs(eh), 1.0e-30)
        @printf(
            "%-22s %4d  %14.6f  %14.6f  %14.6f  %10.2e  %10.2e\n",
            "MultiTry(8) Aziz He-4", N, eh, e1, ew, rel_1w, rel_hw
        )
        flush(stdout)
    end
    return nothing
end

function run_gc_worm_scaling(backend)
    println("\n=== 2. GrandCanonical Worm + CellList Scaling (M = 16, dim = 2, cache_pairs = false, ChainLast) ===")
    @printf(
        "%-14s %4s %6s %3s %9s %12s %11s %12s %10s  %10s  %s\n",
        "Mode", "N", "R", "W", "mem/chKB", "steps/s", "ns/cstep", "ns/bead-st", "vs CPU", "<N>", "Energy"
    )
    println("-"^122)

    M = 16
    every = 20
    steps = 1000
    for N in (32, 64, 128, 256, 512)
        # 8t CPU baseline
        nt = Threads.nthreads()
        s_cpu = make_gc_contact(N, M; seed = 100 + N)
        ex_cpu = ThreadedEx()
        cpu_steps = N >= 256 ? 400 : steps
        # Warmup
        r_cw = Replicas(s_cpu, make_gc_worm_moves(s_cpu); count = nt, executor = ex_cpu)
        measure!(r_cw, (ThermodynamicEnergy(s_cpu), ParticleNumber(s_cpu)); steps = 40, every, executor = ex_cpu)
        # Timed
        r_c = Replicas(s_cpu, make_gc_worm_moves(s_cpu); count = nt, executor = ex_cpu)
        o_c = (ThermodynamicEnergy(s_cpu), ParticleNumber(s_cpu))
        t0 = time_ns()
        measure!(r_c, o_c; steps = cpu_steps, every, executor = ex_cpu)
        el_c = (time_ns() - t0) * 1.0e-9
        cpu_sps = (nt * cpu_steps) / el_c
        @printf(
            "%-14s %4d %6d %3d %9.1f %12.1f %11.2f %12.4f %10s  %10.2f  %.3f\n",
            "CPU $(nt)t", N, nt, 1, Base.summarysize(s_cpu) / 1024.0,
            cpu_sps, el_c * 1.0e9 / (nt * cpu_steps), el_c * 1.0e9 / (nt * cpu_steps * N * M),
            "1.00x", estimate(o_c[2]).mean, estimate(o_c[1]).mean
        )
        flush(stdout)

        for (W, R) in ((1, N >= 512 ? 4096 : 8192), (32, N >= 512 ? 512 : 1024))
            s = make_gc_contact(N, M; seed = 200 + N)
            ex = KernelEx(backend; layout = ChainLast(), lanes_per_chain = W)
            mem_kb = bytes_per_chain(s, make_gc_worm_moves(s), ex) / 1024.0
            # Warmup
            r_w = Replicas(s, make_gc_worm_moves(s); count = min(R, 8), executor = ex)
            measure!(r_w, (ThermodynamicEnergy(s), ParticleNumber(s)); steps = every, every, executor = ex)
            # Timed
            r = Replicas(s, make_gc_worm_moves(s); count = R, executor = ex)
            obs = (ThermodynamicEnergy(s), ParticleNumber(s))
            t0 = time_ns()
            measure!(r, obs; steps, every, executor = ex)
            el = (time_ns() - t0) * 1.0e-9
            sps = (R * steps) / el
            @printf(
                "%-14s %4d %6d %3d %9.1f %12.1f %11.2f %12.4f %9.2fx  %10.2f  %.3f\n",
                "GPU $(W)w", N, R, W, mem_kb,
                sps, el * 1.0e9 / (R * steps), el * 1.0e9 / (R * steps * N * M),
                sps / cpu_sps, estimate(obs[2]).mean, estimate(obs[1]).mean
            )
            flush(stdout)
        end
    end
    return nothing
end

function run_multitry_benchmark(backend)
    println("\n=== 3. Warp-Parallel Multi-Try Metropolis on Dense 3D Aziz He-4 (N = 64, M = 16, GPU 32w, R = 512) ===")
    N, M, R, W = 64, 16, 512, 32
    ex = KernelEx(backend; layout = ChainLast(), lanes_per_chain = W)

    # Sub-experiment A: Fixed large step (step = 0.8 A in liquid He-4)
    println("\n--- A. Fixed large step (step = 0.8 A, Displace/MultiTry weight = 4, Reshape(4) weight = 1) ---")
    @printf(
        "%-18s %4s %8s %8s %10s %10s %10s %10s  %s\n",
        "Move", "K", "acc(%)", "step", "ksteps/s", "tau_int", "eff/s", "eff vs K=1", "Energy"
    )
    println("-"^104)
    base_eff_fixed = 0.0
    for K in (1, 4, 8, 16, 32)
        s = make_stiff_he4(N, M; seed = 800 + K)
        mv = K == 1 ? (Displace(0.8; weight = 4.0), Reshape(4; weight = 1.0)) :
            (MultiTryDisplace(0.8; trials = K, weight = 4.0), Reshape(4; weight = 1.0))
        # Warmup
        r_w = Replicas(s, mv; count = 8, executor = ex)
        measure!(r_w, (ThermodynamicEnergy(s),); steps = 20, every = 10, executor = ex)
        # Equilibrate without tuning (fixed step) then measure
        r = Replicas(s, mv; count = R, executor = ex)
        measure!(r, (ThermodynamicEnergy(s),); steps = 400, every = 20, executor = ex)
        obs = (ThermodynamicEnergy(s),)
        t0 = time_ns()
        measure!(r, obs; steps = 2000, every = 10, executor = ex)
        el = (time_ns() - t0) * 1.0e-9
        e = estimate(obs[1])
        nsamp = sample_count(obs[1])
        tau_int = nsamp / max(e.effective_samples, 1.0)
        eff_s = e.effective_samples / el
        K == 1 && (base_eff_fixed = eff_s)
        acc = 100.0 * sum(m -> acceptance_rate(m[1]), r.moves) / length(r.moves)
        ksps = (R * 2000) / el / 1000.0
        @printf(
            "%-18s %4d %7.2f%% %8.3f %10.1f %10.2f %10.1f %9.2fx  %.3f +/- %.3f\n",
            K == 1 ? "Displace" : "MultiTryDisplace", K, acc, move_size(r.moves[1][1]),
            ksps, tau_int, eff_s, eff_s / base_eff_fixed, e.mean, max(e.error, replica_error(obs[1]))
        )
        flush(stdout)
    end

    # Sub-experiment B: Tuned step (thermalise! tunes step to 40-60% acceptance)
    println("\n--- B. Tuned step (thermalise! 600 steps, Displace/MultiTry weight = 4, Reshape(4) weight = 1) ---")
    @printf(
        "%-18s %4s %8s %8s %10s %10s %10s %10s  %s\n",
        "Move", "K", "acc(%)", "step", "ksteps/s", "tau_int", "eff/s", "eff vs K=1", "Energy"
    )
    println("-"^104)
    base_eff_tuned = 0.0
    for K in (1, 4, 8, 16, 32)
        s = make_stiff_he4(N, M; seed = 900 + K)
        mv = K == 1 ? (Displace(0.5; weight = 4.0), Reshape(4; weight = 1.0)) :
            (MultiTryDisplace(0.5; trials = K, weight = 4.0), Reshape(4; weight = 1.0))
        r = Replicas(s, mv; count = R, executor = ex)
        thermalise!(r; steps = 600, executor = ex)
        obs = (ThermodynamicEnergy(s),)
        t0 = time_ns()
        measure!(r, obs; steps = 2000, every = 10, executor = ex)
        el = (time_ns() - t0) * 1.0e-9
        e = estimate(obs[1])
        nsamp = sample_count(obs[1])
        tau_int = nsamp / max(e.effective_samples, 1.0)
        eff_s = e.effective_samples / el
        K == 1 && (base_eff_tuned = eff_s)
        acc = 100.0 * sum(m -> acceptance_rate(m[1]), r.moves) / length(r.moves)
        avg_step = sum(m -> move_size(m[1]), r.moves) / length(r.moves)
        ksps = (R * 2000) / el / 1000.0
        @printf(
            "%-18s %4d %7.2f%% %8.3f %10.1f %10.2f %10.1f %9.2fx  %.3f +/- %.3f\n",
            K == 1 ? "Displace" : "MultiTryDisplace", K, acc, avg_step,
            ksps, tau_int, eff_s, eff_s / base_eff_tuned, e.mean, max(e.error, replica_error(obs[1]))
        )
        flush(stdout)
    end
    return nothing
end

function main()
    backend = HAS_CUDA ? CUDABackend() : KernelAbstractions.CPU()
    dev_name = HAS_CUDA ? CUDA.name(CUDA.device()) : "KernelAbstractions.CPU()"
    println("PathIntegralMonteCarlo.jl ADR 0106 GPU Benchmark Runner")
    println("  Backend: $dev_name (Julia $(VERSION), CPU threads = $(Threads.nthreads()))")
    flush(stdout)
    run_verification(backend, 32)
    run_gc_worm_scaling(backend)
    run_multitry_benchmark(backend)
    return println("\nALL BENCHMARKS COMPLETE.")
end

main()
