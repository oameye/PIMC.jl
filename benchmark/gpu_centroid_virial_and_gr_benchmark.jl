#!/usr/bin/env julia
# GPU verification and end-to-end benchmark runner for ADR 0107:
# 1. Exact numerical verification on GPU: HostLoop vs 1-thread vs 32-lane workgroup for
#    CentroidVirialEnergy (OpticalLattice, 2D harmonic+interaction, 3D bulk He-4 ShiftedForce + CellList)
#    and PairCorrelation g(r) (2D Contact+CellList, 3D bulk He-4 single-tile and multi-tile).
# 2. End-to-end 3D bulk He-4 (AzizPotential, CutoffMode.ShiftedForce, CellList, N = 64, 128, M = 40, 80):
#    GPU 1t vs GPU 32w throughput, ThermodynamicEnergy vs CentroidVirialEnergy variance reduction
#    and statistical efficiency, observable overhead, and liquid He-4 g(r) peak.
# 3. End-to-end 2D BKT GrandCanonical worm + CellList measurement with PairCorrelation g(r).

using Adapt
using KernelAbstractions
using PathIntegralMonteCarlo
using PathIntegralMonteCarlo: ChainLast, HostLoop
using Printf

if Base.find_package("CUDA") !== nothing
    using CUDA
end
const HAS_CUDA = @isdefined(CUDA) && CUDA.functional()

function make_bulk_he4(N::Int, M::Int; β::Float64 = 0.5, seed::Int = 42, cache_pairs::Bool = false)
    n = 0.02198 # liquid He-4 equilibrium density (atoms / Å^3)
    L = (N / n)^(1 / 3)
    rmax = min(4.5, L / 2)
    U = PrimitivePairInteraction(AzizPotential(); rmax, cutoff = CutoffMode.ShiftedForce)
    return System(NoPotential(), U; N, M, β, L, dim = 3, λ = 6.0596, seed, cache_pairs)
end

function make_he4_moves(s::System)
    m = clamp(nslices(s) ÷ 4, 2, nslices(s) - 1)
    return (Displace(0.35), Reshape(m; weight = 4.0), Permute(m; weight = 2.0))
end

function make_gc_bkt(N::Int, M::Int; seed::Int = 42, cache_pairs::Bool = false)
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

function rel_diff(a::Float64, b::Float64)
    return abs(a - b) / max(abs(a), 1.0e-30)
end

function vec_rel_diff(a::AbstractVector{Float64}, b::AbstractVector{Float64})
    num = sqrt(sum(abs2, a .- b))
    den = max(sqrt(sum(abs2, a)), 1.0e-30)
    return num / den
end

function run_verification(backend, W::Int)
    println("\n=== 1. Numerical Verification on GPU: HostLoop vs 1t vs $(W)w (R = 16, cache_pairs = false) ===")
    @printf(
        "%-30s %4s %4s  %14s  %14s  %14s  %10s  %10s\n",
        "Workload / Observable", "N", "M", "HostLoop", "GPU 1t", "GPU $(W)w", "rel(1t,W)", "rel(H,W)"
    )
    println("-"^112)
    host_ex = KernelEx(HostLoop(); layout = ChainLast())
    gpu1_ex = KernelEx(backend; layout = ChainLast(), lanes_per_chain = 1)
    gpuW_ex = KernelEx(backend; layout = ChainLast(), lanes_per_chain = W)

    # A. Periodic 2D OpticalLattice (CentroidVirialEnergy)
    let
        V_lat = OpticalLattice(2.0, lattice_angles(1))
        mk() = System(V_lat; N = 8, M = 16, β = 1.0, L = 8.0, dim = 2, seed = 801, cache_pairs = false)
        mv() = (Displace(0.8), Reshape(4), Permute(4))
        s_h, s_1, s_w = mk(), mk(), mk()
        r_h = Replicas(s_h, mv(); count = 16, executor = host_ex)
        r_1 = Replicas(s_1, mv(); count = 16, executor = gpu1_ex)
        r_w = Replicas(s_w, mv(); count = 16, executor = gpuW_ex)
        thermalise!(r_h; steps = 200, executor = host_ex)
        thermalise!(r_1; steps = 200, executor = gpu1_ex)
        thermalise!(r_w; steps = 200, executor = gpuW_ex)
        o_h, o_1, o_w = (CentroidVirialEnergy(s_h),), (CentroidVirialEnergy(s_1),), (CentroidVirialEnergy(s_w),)
        measure!(r_h, o_h; steps = 200, every = 10, executor = host_ex)
        measure!(r_1, o_1; steps = 200, every = 10, executor = gpu1_ex)
        measure!(r_w, o_w; steps = 200, every = 10, executor = gpuW_ex)
        eh, e1, ew = estimate(o_h[1]).mean, estimate(o_1[1]).mean, estimate(o_w[1]).mean
        @printf(
            "%-30s %4d %4d  %14.6f  %14.6f  %14.6f  %10.2e  %10.2e\n",
            "OpticalLattice CV", 8, 16, eh, e1, ew, rel_diff(e1, ew), rel_diff(eh, ew)
        )
        flush(stdout)
    end

    # B. 2D HarmonicTrap + HarmonicInteraction (CentroidVirialEnergy)
    let
        mk() = System(HarmonicTrap(1.0), HarmonicInteraction(0.8); N = 8, M = 16, β = 1.0, L = 14.0, dim = 2, seed = 802, initial_extent = 1.5, cache_pairs = false)
        mv() = (Displace(0.8), Reshape(4), Permute(4))
        s_h, s_1, s_w = mk(), mk(), mk()
        r_h = Replicas(s_h, mv(); count = 16, executor = host_ex)
        r_1 = Replicas(s_1, mv(); count = 16, executor = gpu1_ex)
        r_w = Replicas(s_w, mv(); count = 16, executor = gpuW_ex)
        thermalise!(r_h; steps = 200, executor = host_ex)
        thermalise!(r_1; steps = 200, executor = gpu1_ex)
        thermalise!(r_w; steps = 200, executor = gpuW_ex)
        o_h, o_1, o_w = (CentroidVirialEnergy(s_h),), (CentroidVirialEnergy(s_1),), (CentroidVirialEnergy(s_w),)
        measure!(r_h, o_h; steps = 200, every = 10, executor = host_ex)
        measure!(r_1, o_1; steps = 200, every = 10, executor = gpu1_ex)
        measure!(r_w, o_w; steps = 200, every = 10, executor = gpuW_ex)
        eh, e1, ew = estimate(o_h[1]).mean, estimate(o_1[1]).mean, estimate(o_w[1]).mean
        @printf(
            "%-30s %4d %4d  %14.6f  %14.6f  %14.6f  %10.2e  %10.2e\n",
            "2D Harmonic+Int CV", 8, 16, eh, e1, ew, rel_diff(e1, ew), rel_diff(eh, ew)
        )
        flush(stdout)
    end

    # C. 2D Contact + CellList (PairCorrelation g(r))
    let
        mk() = make_gc_bkt(32, 16; seed = 803)
        s_h, s_1, s_w = mk(), mk(), mk()
        r_h = Replicas(s_h, make_gc_worm_moves(s_h); count = 16, executor = host_ex)
        r_1 = Replicas(s_1, make_gc_worm_moves(s_1); count = 16, executor = gpu1_ex)
        r_w = Replicas(s_w, make_gc_worm_moves(s_w); count = 16, executor = gpuW_ex)
        o_h = (PairCorrelation(s_h; nbins = 60, rmax = 4.0),)
        o_1 = (PairCorrelation(s_1; nbins = 60, rmax = 4.0),)
        o_w = (PairCorrelation(s_w; nbins = 60, rmax = 4.0),)
        measure!(r_h, o_h; steps = 200, every = 20, executor = host_ex)
        measure!(r_1, o_1; steps = 200, every = 20, executor = gpu1_ex)
        measure!(r_w, o_w; steps = 200, every = 20, executor = gpuW_ex)
        gh, g1, gw = distribution(o_h[1]).mean, distribution(o_1[1]).mean, distribution(o_w[1]).mean
        @printf(
            "%-30s %4d %4d  %14.6f  %14.6f  %14.6f  %10.2e  %10.2e\n",
            "2D GC Contact+Cell g(r)", 32, 16, maximum(gh), maximum(g1), maximum(gw), vec_rel_diff(g1, gw), vec_rel_diff(gh, gw)
        )
        flush(stdout)
    end

    # D. 3D bulk He-4 (AzizPotential, ShiftedForce, CellList): CV + g(r) (nbins = 100 and 200)
    let
        N, M = 64, 40
        mk() = make_bulk_he4(N, M; seed = 804)
        s_h, s_1, s_w = mk(), mk(), mk()
        r_h = Replicas(s_h, make_he4_moves(s_h); count = 16, executor = host_ex)
        r_1 = Replicas(s_1, make_he4_moves(s_1); count = 16, executor = gpu1_ex)
        r_w = Replicas(s_w, make_he4_moves(s_w); count = 16, executor = gpuW_ex)
        thermalise!(r_h; steps = 100, executor = host_ex)
        thermalise!(r_1; steps = 100, executor = gpu1_ex)
        thermalise!(r_w; steps = 100, executor = gpuW_ex)
        o_h = (CentroidVirialEnergy(s_h), PairCorrelation(s_h; nbins = 100, rmax = 6.0), PairCorrelation(s_h; nbins = 200, rmax = 6.0))
        o_1 = (CentroidVirialEnergy(s_1), PairCorrelation(s_1; nbins = 100, rmax = 6.0), PairCorrelation(s_1; nbins = 200, rmax = 6.0))
        o_w = (CentroidVirialEnergy(s_w), PairCorrelation(s_w; nbins = 100, rmax = 6.0), PairCorrelation(s_w; nbins = 200, rmax = 6.0))
        measure!(r_h, o_h; steps = 100, every = 20, executor = host_ex)
        measure!(r_1, o_1; steps = 100, every = 20, executor = gpu1_ex)
        measure!(r_w, o_w; steps = 100, every = 20, executor = gpuW_ex)
        eh, e1, ew = estimate(o_h[1]).mean, estimate(o_1[1]).mean, estimate(o_w[1]).mean
        @printf(
            "%-30s %4d %4d  %14.6f  %14.6f  %14.6f  %10.2e  %10.2e\n",
            "3D He-4 ShiftedForce CV", N, M, eh, e1, ew, rel_diff(e1, ew), rel_diff(eh, ew)
        )
        for (idx, lbl) in ((2, "3D He-4 g(r) nbins=100"), (3, "3D He-4 g(r) nbins=200"))
            gh, g1, gw = distribution(o_h[idx]).mean, distribution(o_1[idx]).mean, distribution(o_w[idx]).mean
            @printf(
                "%-30s %4d %4d  %14.6f  %14.6f  %14.6f  %10.2e  %10.2e\n",
                lbl, N, M, maximum(gh), maximum(g1), maximum(gw), vec_rel_diff(g1, gw), vec_rel_diff(gh, gw)
            )
        end
        flush(stdout)
    end
    return nothing
end

function run_he4_benchmark(backend)
    println("\n=== 2. End-to-End 3D Bulk He-4 (AzizPotential, ShiftedForce, CellList, β = 0.5 K⁻¹, cache_pairs = false) ===")
    @printf(
        "%-9s %4s %4s %5s %8s %10s %10s  %16s  %16s  %7s  %12s\n",
        "Mode", "N", "M", "R", "time(s)", "ksteps/s", "ns/b-st", "E_th/N (K)", "E_cv/N (K)", "VarRed", "g(r) peak"
    )
    println("-"^124)

    configs = [
        (64, 40, 2048, 512, 1500, 1500, 50),
        (64, 80, 1024, 256, 1500, 1500, 50),
        (128, 40, 1024, 256, 1500, 1500, 50),
        (128, 80, 512, 256, 1000, 1000, 50),
    ]

    for (N, M, R1, R32, therm_steps, meas_steps, every) in configs
        for (label, W, R) in (("GPU 1t", 1, R1), ("GPU 32w", 32, R32))
            ex = KernelEx(backend; layout = ChainLast(), lanes_per_chain = W)
            s = make_bulk_he4(N, M; seed = 900 + N + M)
            rmax_gr = min(6.0, s.L / 2)
            # Warmup compile
            r_w = Replicas(make_bulk_he4(N, M; seed = 999), make_he4_moves(s); count = 4, executor = ex)
            o_w = (ThermodynamicEnergy(s), CentroidVirialEnergy(s), PairCorrelation(s; nbins = 100, rmax = rmax_gr))
            thermalise!(r_w; steps = 20, executor = ex)
            measure!(r_w, o_w; steps = 20, every = 10, executor = ex)

            # Production run
            r = Replicas(s, make_he4_moves(s); count = R, executor = ex)
            thermalise!(r; steps = therm_steps, executor = ex)
            obs = (
                th = ThermodynamicEnergy(s),
                cv = CentroidVirialEnergy(s),
                gr = PairCorrelation(s; nbins = 100, rmax = rmax_gr),
            )
            t0 = time_ns()
            measure!(r, obs; steps = meas_steps, every, executor = ex)
            dt = (time_ns() - t0) * 1.0e-9

            total_steps = Float64(R) * meas_steps
            ksteps_s = total_steps / dt / 1.0e3
            ns_bead_step = dt * 1.0e9 / (total_steps * N * M)
            eth = estimate(obs.th)
            ecv = estimate(obs.cv)
            var_red = (eth.error / max(ecv.error, 1.0e-30))^2
            gr = distribution(obs.gr)
            pk_val, pk_idx = findmax(gr.mean)
            pk_r = gr.axis[pk_idx]
            @printf(
                "%-9s %4d %4d %5d %8.2f %10.1f %10.4f  %7.2f+/-%-6.2f  %7.2f+/-%-6.2f  %6.1fx  %4.2f@%.2fA\n",
                label, N, M, R, dt, ksteps_s, ns_bead_step,
                eth.mean / N, eth.error / N,
                ecv.mean / N, ecv.error / N,
                var_red, pk_val, pk_r
            )
            flush(stdout)
        end
    end
    return nothing
end

function run_bkt_benchmark(backend)
    println("\n=== 3. End-to-End 2D BKT GrandCanonical Worm + CellList + PairCorrelation g(r) ===")
    @printf(
        "%-9s %4s %4s %5s %8s %10s  %14s  %14s  %12s\n",
        "Mode", "N0", "M", "R", "time(s)", "ksteps/s", "<N>", "E_th", "g(r) max"
    )
    println("-"^96)
    N, M = 64, 16
    for (label, W, R) in (("GPU 1t", 1, 2048), ("GPU 32w", 32, 512))
        ex = KernelEx(backend; layout = ChainLast(), lanes_per_chain = W)
        s = make_gc_bkt(N, M; seed = 950)
        r_w = Replicas(make_gc_bkt(N, M; seed = 951), make_gc_worm_moves(s); count = 4, executor = ex)
        o_w = (ThermodynamicEnergy(s), ParticleNumber(s), PairCorrelation(s; nbins = 80, rmax = 5.0))
        measure!(r_w, o_w; steps = 20, every = 10, executor = ex)

        r = Replicas(s, make_gc_worm_moves(s); count = R, executor = ex)
        obs = (
            th = ThermodynamicEnergy(s),
            n = ParticleNumber(s),
            gr = PairCorrelation(s; nbins = 80, rmax = 5.0),
        )
        t0 = time_ns()
        measure!(r, obs; steps = 2_000, every = 50, executor = ex)
        dt = (time_ns() - t0) * 1.0e-9
        ksteps_s = Float64(R) * 2_000 / dt / 1.0e3
        en = estimate(obs.n)
        eth = estimate(obs.th)
        gr = distribution(obs.gr)
        @printf(
            "%-9s %4d %4d %5d %8.2f %10.1f  %6.2f+/-%-5.2f  %7.2f+/-%-5.2f  %8.4f\n",
            label, N, M, R, dt, ksteps_s, en.mean, en.error, eth.mean, eth.error, maximum(gr.mean)
        )
        flush(stdout)
    end
    return nothing
end

function main()
    println("Julia ", VERSION, ", threads = ", Threads.nthreads(), ", HAS_CUDA = ", HAS_CUDA)
    if HAS_CUDA
        println("GPU: ", CUDA.name(CUDA.device()))
        backend = CUDABackend()
        W = 32
    else
        println("No CUDA GPU detected; running on KernelAbstractions.CPU() with W = 4")
        backend = KernelAbstractions.CPU()
        W = 4
    end
    run_verification(backend, W)
    return if HAS_CUDA
        run_he4_benchmark(backend)
        run_bkt_benchmark(backend)
    end
end

main()
