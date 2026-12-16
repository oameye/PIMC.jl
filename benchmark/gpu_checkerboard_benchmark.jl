# Public-API benchmark runner for CheckerboardEx (GPU spatial domain decomposition)
# vs 8-thread CPU (ThreadedEx + CellList) at N = 1024, 4096, 16384, 32768 for R = 1 and R = 4.
#
# Usage:
#   julia --project=benchmark -t 8 benchmark/gpu_checkerboard_benchmark.jl [--verify] [--cuda]

using PathIntegralMonteCarlo
using PathIntegralMonteCarlo: ChainLast
using Printf
using Adapt
using KernelAbstractions

const USE_CUDA = "--cuda" in ARGS
const DO_VERIFY = "--verify" in ARGS

if USE_CUDA
    using CUDA
    const GPU_BACKEND = CUDABackend()
else
    const GPU_BACKEND = KernelAbstractions.CPU()
end

function make_model(model::String, N::Int; M::Int = 16, seed::Int = 42)
    if model == "contact2d"
        n = 0.05
        L = sqrt(N / n)
        U = ContactInteraction(0.5; rmax = 1.5, ngrid = 32)
        s = System(NoPotential(), U; N, M, β = 1.0, L, dim = 2, λ = 0.5, seed, cache_pairs = false)
        moves = (Displace(0.5), Reshape(2; weight = Float64(M)))
        return s, moves
    elseif model == "hardcore3d"
        ρ = 0.05
        L = (N / ρ)^(1 / 3)
        U = PairPotentialInteraction(HardCorePotential(0.2); rmax = 1.0, ngrid = 32)
        s = System(NoPotential(), U; N, M, β = 1.0, L, dim = 3, λ = 0.5, seed, cache_pairs = false)
        moves = (Displace(0.4), Reshape(2; weight = Float64(M)))
        return s, moves
    elseif model == "helium3d"
        ρ = 0.021836
        L = (N / ρ)^(1 / 3)
        U = PrimitivePairInteraction(AzizPotential(); rmax = 6.0, cutoff = CutoffMode.ShiftedForce)
        s = System(NoPotential(), U; N, M, β = 0.5, L, dim = 3, λ = 6.0596, seed, cache_pairs = false)
        moves = (Displace(0.4), Reshape(2; weight = Float64(M)))
        return s, moves
    else
        error("unknown model: $model")
    end
end

function verify_backends()
    println("=== Numerical verification: KernelAbstractions.CPU() vs $(GPU_BACKEND) ===")
    ka_cpu = CheckerboardEx(KernelAbstractions.CPU(); ncells = 4, worldline_sweeps = 1)
    ka_gpu = CheckerboardEx(GPU_BACKEND; ncells = 4, worldline_sweeps = 1)
    for (name, s_cpu, s_gpu) in (
            (
                "2D Contact",
                System(NoPotential(), ContactInteraction(0.5; rmax = 1.2, ngrid = 16); N = 32, M = 8, β = 1.0, L = 12.0, dim = 2, seed = 501, cache_pairs = false),
                System(NoPotential(), ContactInteraction(0.5; rmax = 1.2, ngrid = 16); N = 32, M = 8, β = 1.0, L = 12.0, dim = 2, seed = 501, cache_pairs = false),
            ),
            (
                "3D HardCore",
                System(NoPotential(), PairPotentialInteraction(HardCorePotential(0.2); rmax = 1.0, ngrid = 16); N = 32, M = 8, β = 1.0, L = 8.0, dim = 3, seed = 502, cache_pairs = false),
                System(NoPotential(), PairPotentialInteraction(HardCorePotential(0.2); rmax = 1.0, ngrid = 16); N = 32, M = 8, β = 1.0, L = 8.0, dim = 3, seed = 502, cache_pairs = false),
            ),
            (
                "3D Aziz He-4",
                System(NoPotential(), PrimitivePairInteraction(AzizPotential(); rmax = 4.5, cutoff = CutoffMode.ShiftedForce); N = 32, M = 8, β = 0.25, L = 22.0, λ = 6.0596, dim = 3, seed = 503, cache_pairs = false),
                System(NoPotential(), PrimitivePairInteraction(AzizPotential(); rmax = 4.5, cutoff = CutoffMode.ShiftedForce); N = 32, M = 8, β = 0.25, L = 22.0, λ = 6.0596, dim = 3, seed = 503, cache_pairs = false),
            ),
        )
        r_cpu = Replicas(s_cpu, (Displace(0.4), Reshape(2)); count = 2, executor = ka_cpu)
        r_gpu = Replicas(s_gpu, (Displace(0.4), Reshape(2)); count = 2, executor = ka_gpu)
        thermalise!(r_cpu; steps = 10, executor = ka_cpu)
        thermalise!(r_gpu; steps = 10, executor = ka_gpu)
        o_cpu = (ThermodynamicEnergy(s_cpu),)
        o_gpu = (ThermodynamicEnergy(s_gpu),)
        measure!(r_cpu, o_cpu; steps = 20, every = 2, executor = ka_cpu)
        measure!(r_gpu, o_gpu; steps = 20, every = 2, executor = ka_gpu)
        ec = estimate(o_cpu[1]).mean
        eg = estimate(o_gpu[1]).mean
        rel = abs(ec - eg) / max(abs(ec), 1.0)
        @printf("  %-14s: E_cpu = %12.6f, E_gpu = %12.6f, rel_diff = %.3e\n", name, ec, eg, rel)
        rel < 1.0e-10 || error("Verification failed for $name: rel_diff = $rel")
    end
    return println()
end

function bench_cpu(s::System, moves::Tuple, model::String, N::Int, R::Int; M::Int = 16)
    ex = ThreadedEx()
    r = Replicas(s, moves; count = R, executor = ex)
    # Warm-up
    thermalise!(r; steps = 200, executor = ex)
    # For helium3d (PrimitivePairInteraction, unpruned on CPU), cap CPU steps so benchmark finishes in seconds
    cpu_steps = model == "helium3d" ? max(100, 8_192 ÷ max(1, N ÷ 256)) : max(2_000, 100_000 ÷ max(1, N ÷ 1024))
    t0 = time_ns()
    thermalise!(r; steps = cpu_steps, executor = ex)
    dt = (time_ns() - t0) * 1.0e-9
    # Each step is Displace (weight 1, M beads) or Reshape(2) (weight M, 1 bead):
    # expected beads attempted per step = (1 * M + M * 1) / (M + 1) = 2M / (M + 1)
    beads_per_step = (2.0 * M) / (M + 1.0)
    total_beads = R * cpu_steps * beads_per_step
    mbeads_s = total_beads / dt / 1.0e6
    sweeps_s = (total_beads / (N * M)) / dt
    return (; dt, mbeads_s, sweeps_s)
end

function bench_gpu(s::System, moves::Tuple, model::String, N::Int, R::Int; M::Int = 16, gpu_sweeps::Int = 100)
    ex = CheckerboardEx(GPU_BACKEND; layout = ChainLast(), worldline_sweeps = 0)
    r = Replicas(s, moves; count = R, executor = ex)
    # Warm-up (JIT + kernel compilation)
    thermalise!(r; steps = 2, executor = ex)
    if USE_CUDA
        CUDA.synchronize()
    end
    t0 = time_ns()
    thermalise!(r; steps = gpu_sweeps, executor = ex)
    if USE_CUDA
        CUDA.synchronize()
    end
    dt = (time_ns() - t0) * 1.0e-9
    # Each checkerboard sweep attempts all N * M beads per chain (R * N * M total)
    total_beads = Float64(R) * Float64(N) * Float64(M) * Float64(gpu_sweeps)
    mbeads_s = total_beads / dt / 1.0e6
    sweeps_s = (Float64(R) * Float64(gpu_sweeps)) / dt
    mem_mb = 0.0
    if USE_CUDA
        # Device memory of positions, potentials, and checkerboard Int32 cell arrays
        r_cut = model == "contact2d" ? 1.5 : (model == "hardcore3d" ? 1.0 : 6.0)
        dim = model == "contact2d" ? 2 : 3
        L = model == "contact2d" ? sqrt(N / 0.05) : (model == "hardcore3d" ? (N / 0.05)^(1 / 3) : (N / 0.021836)^(1 / 3))
        max_mem = max(4, 2 * floor(Int, 65_536^(1 / dim) / 2))
        target_n = max(4, 2 * floor(Int, N^(1 / dim) / 2))
        max_rcut = 2 * floor(Int, L / (2.0 * r_cut * (1.0 + 1.0e-9)))
        nc = min(max_rcut, min(max_mem, target_n))
        ntotal = nc^dim
        bytes = R * (dim * M * N * 8 + M * N * 8 + (ntotal + 2 * N) * M * 4)
        mem_mb = bytes / (1024.0 * 1024.0)
    end
    return (; dt, mbeads_s, sweeps_s, mem_mb)
end

function main()
    println("Julia ", VERSION, " | threads = ", Threads.nthreads(), " | backend = ", GPU_BACKEND)
    if USE_CUDA
        println("CUDA device: ", CUDA.name(CUDA.device()))
    end
    DO_VERIFY && verify_backends()

    models = ("contact2d", "hardcore3d", "helium3d")
    Ns = (1024, 4096, 16384, 32768)
    Rs = (1, 4)

    for model in models
        println("\n=== Model: $model (M = 16) ===")
        @printf(
            "%-6s %-3s | %12s %11s | %12s %11s %8s | %8s\n",
            "N", "R", "CPU Mbead/s", "CPU sw/s", "GPU Mbead/s", "GPU sw/s", "Mem(MB)", "Speedup"
        )
        println("-"^86)
        for N in Ns
            s, moves = make_model(model, N)
            gpu_sweeps = N <= 4096 ? 100 : 50
            for R in Rs
                cpu = bench_cpu(s, moves, model, N, R)
                gpu = bench_gpu(s, moves, model, N, R; gpu_sweeps)
                speedup = gpu.mbeads_s / cpu.mbeads_s
                @printf(
                    "%-6d %-3d | %12.2f %11.2f | %12.2f %11.2f %8.1f | %7.2fx\n",
                    N, R, cpu.mbeads_s, cpu.sweeps_s, gpu.mbeads_s, gpu.sweeps_s, gpu.mem_mb, speedup
                )
                flush(stdout)
            end
        end
    end
    return
end

main()
