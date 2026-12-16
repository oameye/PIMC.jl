# Public-API bosonic superfluidity validation and large-N scaling benchmark for CheckerboardEx
# with checkerboard-parallel bosonic 2-particle permutations and on-device parallel observables
# (ThermodynamicEnergy, CentroidVirialEnergy, WindingSuperfluidFraction, PairCorrelation g(r)).
#
# Usage:
#   julia --project=benchmark -t 8 benchmark/gpu_checkerboard_bosons_benchmark.jl [--verify] [--cuda]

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

function verify_backends()
    println("=== 1. Exact Backend Verification: KernelAbstractions.CPU() vs $(GPU_BACKEND) ===")
    U = PrimitivePairInteraction(AzizPotential(); rmax = 4.5, cutoff = CutoffMode.ShiftedForce)
    ex_cpu = CheckerboardEx(KernelAbstractions.CPU(); ncells = 4, worldline_sweeps = 1, permute_sweeps = 1, permute_slices = 3)
    ex_gpu = CheckerboardEx(GPU_BACKEND; ncells = 4, worldline_sweeps = 1, permute_sweeps = 1, permute_slices = 3)
    s_cpu = System(NoPotential(), U; N = 32, M = 8, β = 0.5, L = 19.0, λ = 6.0596, dim = 3, seed = 601, cache_pairs = false)
    s_gpu = System(NoPotential(), U; N = 32, M = 8, β = 0.5, L = 19.0, λ = 6.0596, dim = 3, seed = 601, cache_pairs = false)
    r_cpu = Replicas(s_cpu, (Displace(0.4), Reshape(3), Permute(3)); count = 2, executor = ex_cpu)
    r_gpu = Replicas(s_gpu, (Displace(0.4), Reshape(3), Permute(3)); count = 2, executor = ex_gpu)
    thermalise!(r_cpu; steps = 15, executor = ex_cpu)
    thermalise!(r_gpu; steps = 15, executor = ex_gpu)
    o_cpu = (
        ThermodynamicEnergy(s_cpu),
        CentroidVirialEnergy(s_cpu),
        WindingSuperfluidFraction(s_cpu),
        PairCorrelation(s_cpu; rmax = 8.0, nbins = 32),
    )
    o_gpu = (
        ThermodynamicEnergy(s_gpu),
        CentroidVirialEnergy(s_gpu),
        WindingSuperfluidFraction(s_gpu),
        PairCorrelation(s_gpu; rmax = 8.0, nbins = 32),
    )
    measure!(r_cpu, o_cpu; steps = 30, every = 2, executor = ex_cpu)
    measure!(r_gpu, o_gpu; steps = 30, every = 2, executor = ex_gpu)
    for (label, idx) in (("ThermodynamicEnergy", 1), ("CentroidVirialEnergy", 2), ("WindingSuperfluid", 3))
        vc = estimate(o_cpu[idx]).mean
        vg = estimate(o_gpu[idx]).mean
        rel = abs(vc - vg) / max(abs(vc), 1.0)
        @printf("  %-22s: CPU = %12.6f, GPU = %12.6f, rel_diff = %.3e\n", label, vc, vg, rel)
        rel < 1.0e-10 || error("Verification failed for $label: rel_diff = $rel")
    end
    gc = distribution(o_cpu[4]).mean
    gg = distribution(o_gpu[4]).mean
    g_rel = maximum(abs.(gc .- gg)) / max(maximum(abs.(gc)), 1.0)
    @printf("  %-22s: max_rel_diff = %.3e\n\n", "PairCorrelation g(r)", g_rel)
    g_rel < 1.0e-10 || error("Verification failed for PairCorrelation: g_rel = $g_rel")
    return flush(stdout)
end

function validate_bosonic_superfluidity()
    println("=== 2. Bosonic Superfluidity Validation: CheckerboardEx($(GPU_BACKEND)) vs ThreadedEx ===")
    cpu_ex = ThreadedEx()

    # Case A: Cold 2D interacting Bose gas (strong exchange & superfluid winding ~ 0.88)
    U_2d = ContactInteraction(0.4; rmax = 0.8, ngrid = 24)
    gpu_2d = CheckerboardEx(GPU_BACKEND; ncells = 4, worldline_sweeps = 1, permute_sweeps = 2, permute_slices = 1)
    s_g2 = System(NoPotential(), U_2d; N = 8, M = 8, β = 2.5, L = 4.5, λ = 0.5, dim = 2, seed = 701, cache_pairs = false)
    s_c2 = System(NoPotential(), U_2d; N = 8, M = 8, β = 2.5, L = 4.5, λ = 0.5, dim = 2, seed = 801, cache_pairs = false)
    r_g2 = Replicas(s_g2, (Displace(0.5), Reshape(3), Permute(3)); count = 8, executor = gpu_2d)
    r_c2 = Replicas(s_c2, (Displace(0.5), Reshape(3), Permute(3)); count = 8, executor = cpu_ex)
    thermalise!(r_g2; steps = 1_000, executor = gpu_2d)
    thermalise!(r_c2; steps = 12_000, executor = cpu_ex)
    o_g2 = (ThermodynamicEnergy(s_g2), WindingSuperfluidFraction(s_g2), PermutationCycles(s_g2))
    o_c2 = (ThermodynamicEnergy(s_c2), WindingSuperfluidFraction(s_c2), PermutationCycles(s_c2))
    measure!(r_g2, o_g2; steps = 3_500, every = 2, executor = gpu_2d)
    measure!(r_c2, o_c2; steps = 50_000, every = 20, executor = cpu_ex)
    println("  [2D ContactInteraction Bosons: N=8, M=8, beta=2.5, L=4.5]")
    for (label, idx) in (("E_thermo", 1), ("rho_s/rho", 2), ("exchange_frac", 3))
        eg, ec = estimate(o_g2[idx]), estimate(o_c2[idx])
        sg = max(eg.error, replica_error(o_g2[idx]))
        sc = max(ec.error, replica_error(o_c2[idx]))
        pull = (eg.mean - ec.mean) / hypot(sg, sc)
        @printf(
            "    %-15s: GPU = %9.5f +- %.5f | CPU = %9.5f +- %.5f | pull = %+5.2f sigma\n",
            label, eg.mean, sg, ec.mean, sc, pull
        )
        abs(pull) < 4.0 || error("2D bosonic validation failed for $label: pull = $pull")
    end

    # Case B: Cold 3D bosonic He-4 (AzizPotential, ShiftedForce)
    U_he = PrimitivePairInteraction(AzizPotential(); rmax = 4.5, cutoff = CutoffMode.ShiftedForce)
    gpu_3d = CheckerboardEx(GPU_BACKEND; ncells = 4, worldline_sweeps = 1, permute_sweeps = 2)
    s_g3 = System(NoPotential(), U_he; N = 32, M = 10, β = 0.6, L = 19.0, λ = 6.0596, dim = 3, seed = 702, cache_pairs = false)
    s_c3 = System(NoPotential(), U_he; N = 32, M = 10, β = 0.6, L = 19.0, λ = 6.0596, dim = 3, seed = 802, cache_pairs = false)
    r_g3 = Replicas(s_g3, (Displace(0.5), Reshape(4), Permute(4)); count = 8, executor = gpu_3d)
    r_c3 = Replicas(s_c3, (Displace(0.5), Reshape(4), Permute(4)); count = 8, executor = cpu_ex)
    thermalise!(r_g3; steps = 400, executor = gpu_3d)
    thermalise!(r_c3; steps = 10_000, executor = cpu_ex)
    o_g3 = (ThermodynamicEnergy(s_g3), CentroidVirialEnergy(s_g3), WindingSuperfluidFraction(s_g3), PairCorrelation(s_g3; rmax = 8.0, nbins = 20))
    o_c3 = (ThermodynamicEnergy(s_c3), CentroidVirialEnergy(s_c3), WindingSuperfluidFraction(s_c3), PairCorrelation(s_c3; rmax = 8.0, nbins = 20))
    measure!(r_g3, o_g3; steps = 1_200, every = 2, executor = gpu_3d)
    measure!(r_c3, o_c3; steps = 35_000, every = 20, executor = cpu_ex)
    println("  [3D Bosonic He-4 (Aziz ShiftedForce): N=32, M=10, beta=0.6, L=19.0]")
    for (label, idx) in (("E_thermo", 1), ("E_centroid_vir", 2), ("rho_s/rho", 3))
        eg, ec = estimate(o_g3[idx]), estimate(o_c3[idx])
        sg = max(eg.error, replica_error(o_g3[idx]))
        sc = max(ec.error, replica_error(o_c3[idx]))
        denom = hypot(sg, sc)
        pull = denom > 0 ? (eg.mean - ec.mean) / denom : 0.0
        @printf(
            "    %-15s: GPU = %9.5f +- %.5f | CPU = %9.5f +- %.5f | pull = %+5.2f sigma\n",
            label, eg.mean, sg, ec.mean, sc, pull
        )
        abs(pull) < 4.0 || error("3D He-4 bosonic validation failed for $label: pull = $pull")
    end
    gg3, gc3 = distribution(o_g3[4]), distribution(o_c3[4])
    ok_bins = count(i -> abs(gg3.mean[i] - gc3.mean[i]) < 4 * hypot(gg3.error[i], gc3.error[i]) + 0.05, eachindex(gg3.mean))
    @printf("    %-15s: %d/%d bins within 4 sigma\n\n", "g(r)", ok_bins, length(gg3.mean))
    return flush(stdout)
end

function bench_large_n_bosons()
    println("=== 3. Large-N Bosonic Scaling Benchmark (Permutations + On-Device Parallel Observables) ===")
    Ns = (1024, 4096, 16384)
    Rs = (1, 4)
    M = 16
    every = 5

    for (model_name, make_fn) in (
            (
                "2D BKT Bosons (ContactInteraction, n=0.25, beta=2.0, M=16)",
                N -> begin
                    L = sqrt(N / 0.25)
                    U = ContactInteraction(0.4; rmax = 1.2, ngrid = 32)
                    s = System(NoPotential(), U; N, M, β = 2.0, L, λ = 0.5, dim = 2, seed = 901, cache_pairs = false)
                    obs = (ThermodynamicEnergy(s), WindingSuperfluidFraction(s), PairCorrelation(s; rmax = 4.0, nbins = 64))
                    return s, obs
                end,
            ),
            (
                "3D Bosonic He-4 (Aziz ShiftedForce, rho=0.021836, beta=0.6, M=16)",
                N -> begin
                    L = (N / 0.021836)^(1 / 3)
                    U = PrimitivePairInteraction(AzizPotential(); rmax = 4.5, cutoff = CutoffMode.ShiftedForce)
                    s = System(NoPotential(), U; N, M, β = 0.6, L, λ = 6.0596, dim = 3, seed = 902, cache_pairs = false)
                    obs = (ThermodynamicEnergy(s), CentroidVirialEnergy(s), WindingSuperfluidFraction(s), PairCorrelation(s; rmax = 8.0, nbins = 64))
                    return s, obs
                end,
            ),
        )
        println("\n--- $model_name ---")
        @printf(
            "%-6s %-3s | %10s %11s %11s | %10s %10s\n",
            "N", "R", "ms/sweep", "GPU sw/s", "GPU Mbead/s", "E_th/N", "rho_s/rho"
        )
        println("-"^76)
        for N in Ns
            sweeps = N <= 4096 ? 100 : 50
            for R in Rs
                s, obs = make_fn(N)
                ex = CheckerboardEx(GPU_BACKEND; layout = ChainLast(), worldline_sweeps = 0, permute_sweeps = 1)
                r = Replicas(s, (Displace(0.4), Reshape(2), Permute(4)); count = R, executor = ex)
                # Warm-up (JIT + kernel compilation)
                measure!(r, obs; steps = every, every = every, executor = ex)
                USE_CUDA && CUDA.synchronize()
                # Reset observables for timed measurement
                _, obs_timed = make_fn(N)
                t0 = time_ns()
                measure!(r, obs_timed; steps = sweeps, every = every, executor = ex)
                USE_CUDA && CUDA.synchronize()
                dt = (time_ns() - t0) * 1.0e-9
                ms_per_sw = 1000.0 * dt / sweeps
                sw_s = (Float64(R) * Float64(sweeps)) / dt
                mbeads_s = (Float64(R) * Float64(N) * Float64(M) * Float64(sweeps)) / dt / 1.0e6
                e_per_n = estimate(obs_timed[1]).mean / N
                wsf_idx = length(obs_timed) == 4 ? 3 : 2
                rs = estimate(obs_timed[wsf_idx]).mean
                @printf(
                    "%-6d %-3d | %10.2f %11.2f %11.2f | %10.4f %10.5f\n",
                    N, R, ms_per_sw, sw_s, mbeads_s, e_per_n, rs
                )
                flush(stdout)
            end
        end
    end
    return
end

function main()
    println("Julia ", VERSION, " | threads = ", Threads.nthreads(), " | backend = ", GPU_BACKEND)
    if USE_CUDA
        println("CUDA device: ", CUDA.name(CUDA.device()))
    end
    println()
    DO_VERIFY && verify_backends()
    DO_VERIFY && validate_bosonic_superfluidity()
    return bench_large_n_bosons()
end

main()
