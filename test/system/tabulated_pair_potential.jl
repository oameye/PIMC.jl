# TabulatedPairPotential and read_lammps_table:
# exact cubic spline reproduction on uniform and non-uniform grids, boundary & extrapolation
# rules, input validation, high-precision agreement with AzizPotential across Primitive,
# TakahashiImada, PairPotentialInteraction, CentroidVirialEnergy, KernelEx(CPU()), and
# CheckerboardEx(CPU()), plus LAMMPS pair_style table round-trip and error handling.
using PIMC, Test, KernelAbstractions
using PIMC: pair_potential, pair_potential_derivative, pair_potential_second_derivative,
    core_radius, has_gradient, has_hessian, prepare_interaction,
    pair_action, pair_action_derivative, pair_virial, pair_gradient, pair_hessian,
    ChainLast, HostLoop, check_invariants

@testset "Not-a-knot cubic spline reproduces cubic polynomials exactly" begin
    f(r) = 1.5 - 2.3 * r + 0.7 * r^2 - 0.12 * r^3
    df(r) = -2.3 + 1.4 * r - 0.36 * r^2
    d2f(r) = 1.4 - 0.72 * r

    # Uniform (including minimal n = 4) and non-uniform grids
    grids = (
        collect(range(0.0, 3.0; length = 4)),
        collect(range(0.5, 4.5; length = 21)),
        [0.0, 0.3, 1.1, 2.7],
        [0.2, 0.35, 0.6, 1.0, 1.8, 3.1, 5.0],
    )
    for rgrid in grids
        V = TabulatedPairPotential(rgrid, f.(rgrid))
        @test has_gradient(V)
        @test has_hessian(V)
        @test core_radius(V) == 0.0
        for r in range(rgrid[1], rgrid[end]; length = 50)
            @test pair_potential(V, Float64(r)) ≈ f(r) atol = 1.0e-12 rtol = 1.0e-12
            @test pair_potential_derivative(V, Float64(r)) ≈ df(r) atol = 1.0e-11 rtol = 1.0e-11
            @test pair_potential_second_derivative(V, Float64(r)) ≈ d2f(r) atol = 1.0e-10 rtol = 1.0e-10
        end
    end
end

@testset "Boundary extrapolation, cutoff, and core radius" begin
    rgrid = [1.0, 1.5, 2.5, 4.0, 6.0]
    ugrid = [100.0, 30.0, 5.0, -1.0, -0.05]
    V = TabulatedPairPotential(rgrid, ugrid; core = 0.4)
    @test core_radius(V) == 0.4

    # Below rmin: C1 linear extrapolation V(rmin) + V'(rmin) * (r - rmin)
    v0 = pair_potential(V, 1.0)
    dv0 = pair_potential_derivative(V, 1.0)
    @test dv0 < 0.0
    for r in (0.5, 0.8, 0.999)
        @test pair_potential(V, r) ≈ v0 + dv0 * (r - 1.0) atol = 1.0e-12
        @test pair_potential_derivative(V, r) == dv0
        @test pair_potential_second_derivative(V, r) == 0.0
    end

    # At rmax: evaluates spline endpoint; strictly above rmax: returns 0.0
    @test pair_potential(V, 6.0) ≈ -0.05 atol = 1.0e-14
    @test pair_potential(V, 6.0001) === 0.0
    @test pair_potential_derivative(V, 6.0001) === 0.0
    @test pair_potential_second_derivative(V, 6.0001) === 0.0
end

@testset "Input validation" begin
    @test_throws ArgumentError TabulatedPairPotential([0.0, 1.0, 2.0], [1.0, 2.0, 3.0]) # < 4 points
    @test_throws ArgumentError TabulatedPairPotential([0.0, 1.0, 2.0, 3.0], [1.0, 2.0, 3.0]) # length mismatch
    @test_throws ArgumentError TabulatedPairPotential([-0.1, 1.0, 2.0, 3.0], [1.0, 2.0, 3.0, 4.0]) # negative r
    @test_throws ArgumentError TabulatedPairPotential([0.0, 1.0, 1.0, 3.0], [1.0, 2.0, 3.0, 4.0]) # non-increasing
    @test_throws ArgumentError TabulatedPairPotential([0.0, 2.0, 1.0, 3.0], [1.0, 2.0, 3.0, 4.0]) # unsorted
    @test_throws ArgumentError TabulatedPairPotential([0.0, 1.0, NaN, 3.0], [1.0, 2.0, 3.0, 4.0])
    @test_throws ArgumentError TabulatedPairPotential([0.0, 1.0, 2.0, 3.0], [1.0, Inf, 3.0, 4.0])
    @test_throws ArgumentError TabulatedPairPotential([0.0, 1.0, 2.0, 3.0], [1.0, 2.0, 3.0, 4.0]; core = -0.1)
    @test_throws ArgumentError TabulatedPairPotential([0.0, 1.0, 2.0, 3.0], [1.0, 2.0, 3.0, 4.0]; core = 3.0)
    @test_throws ArgumentError TabulatedPairPotential([0.0, 1.0, 2.0, 3.0], [1.0, 2.0, 3.0, 4.0]; core = Inf)
end

@testset "Interpolation accuracy vs AzizPotential (uniform and non-uniform)" begin
    aziz = AzizPotential()
    r_unif = collect(range(0.0, 6.0; length = 601))
    V_unif = TabulatedPairPotential(r_unif, [pair_potential(aziz, r) for r in r_unif])

    # Non-uniform grid clustered near the steep core and potential minimum
    r_nonunif = vcat(
        collect(range(0.0, 2.0; length = 101)),
        collect(range(2.01, 4.0; length = 200)),
        collect(range(4.02, 6.0; length = 100)),
    )
    V_nonunif = TabulatedPairPotential(r_nonunif, [pair_potential(aziz, r) for r in r_nonunif])

    # Evaluate across the physically active range [1.5, 5.95] A (including midpoints between knots)
    # Note: at r = 1.5 A, AzizPotential has V ~ 7e3 K and V'' ~ 1.4e5 K/A^2, so we measure
    # relative error normalized by max(1, |exact|) across [1.5, 5.95] A.
    probe = collect(range(1.505, 5.955; length = 500))
    for (label, Vtab) in (("uniform", V_unif), ("non-uniform", V_nonunif))
        rel_v = maximum(abs(pair_potential(Vtab, r) - pair_potential(aziz, r)) / max(1.0, abs(pair_potential(aziz, r))) for r in probe)
        rel_dv = maximum(abs(pair_potential_derivative(Vtab, r) - pair_potential_derivative(aziz, r)) / max(1.0, abs(pair_potential_derivative(aziz, r))) for r in probe)
        rel_d2v = maximum(abs(pair_potential_second_derivative(Vtab, r) - pair_potential_second_derivative(aziz, r)) / max(1.0, abs(pair_potential_second_derivative(aziz, r))) for r in probe)
        @info "TabulatedPairPotential ($label) vs AzizPotential on [1.5, 5.95] A" rel_v rel_dv rel_d2v
        @test rel_v < 1.0e-6
        @test rel_dv < 1.0e-4
        # AzizPotential's damping function F(x) = exp(-(D/x - 1)^2) has a jump in F'' at x = D (r ~ 3.683 A).
        @test rel_d2v < 2.0e-2

        # Shifted-force PrimitivePairInteraction terms
        U_tab = PrimitivePairInteraction(Vtab; rmax = 5.0, cutoff = CutoffMode.ShiftedForce)
        U_aziz = PrimitivePairInteraction(aziz; rmax = 5.0, cutoff = CutoffMode.ShiftedForce)
        τ, λ = 0.025, 6.0596
        for r in (2.2, 2.6, 2.9673, 3.5, 4.5)
            rr = r^2
            @test pair_action(U_tab, rr, rr, 0.0, τ, λ) ≈ pair_action(U_aziz, rr, rr, 0.0, τ, λ) rtol = 1.0e-6 atol = 1.0e-6
            @test pair_action_derivative(U_tab, rr, rr, 0.0, τ, λ) ≈ pair_action_derivative(U_aziz, rr, rr, 0.0, τ, λ) rtol = 1.0e-6 atol = 1.0e-5
            @test pair_virial(U_tab, rr) ≈ pair_virial(U_aziz, rr) rtol = 1.0e-5 atol = 1.0e-4
            @test pair_gradient(U_tab, rr) ≈ pair_gradient(U_aziz, rr) rtol = 1.0e-5 atol = 1.0e-4
            @test pair_hessian(U_tab, rr) ≈ pair_hessian(U_aziz, rr) rtol = 1.0e-3 atol = 1.0e-2
        end
    end

    # PairPotentialInteraction (matrix-squared pair propagator) agreement
    τ, λ = 0.05, 6.0596
    P_tab = prepare_interaction(PairPotentialInteraction(V_unif; rmax = 4.0, ngrid = 40, nangle = 12, nsquare = 6, cutoff = CutoffMode.ShiftedForce), 3, τ, λ)
    P_aziz = prepare_interaction(PairPotentialInteraction(aziz; rmax = 4.0, ngrid = 40, nangle = 12, nsquare = 6, cutoff = CutoffMode.ShiftedForce), 3, τ, λ)
    for (r, r′, d) in ((2.5, 2.6, 0.3), (3.0, 3.1, 0.4), (3.4, 3.2, 0.5))
        @test pair_action(P_tab, r^2, r′^2, d^2, τ, λ) ≈ pair_action(P_aziz, r^2, r′^2, d^2, τ, λ) atol = 1.0e-5
        @test pair_action_derivative(P_tab, r^2, r′^2, d^2, τ, λ) ≈ pair_action_derivative(P_aziz, r^2, r′^2, d^2, τ, λ) atol = 1.0e-4
    end
end

@testset "Finite-M PIMC agreement with AzizPotential: Primitive, TakahashiImada, CentroidVirialEnergy" begin
    aziz = AzizPotential()
    r_tab = collect(range(0.0, 6.0; length = 601))
    V_tab = TabulatedPairPotential(r_tab, [pair_potential(aziz, r) for r in r_tab])

    U_aziz = PrimitivePairInteraction(aziz; rmax = 4.0, cutoff = CutoffMode.ShiftedForce)
    U_tab = PrimitivePairInteraction(V_tab; rmax = 4.0, cutoff = CutoffMode.ShiftedForce)

    # 3D He-4 dimer/few-body gas at finite M: both Primitive and TakahashiImada
    for (act_name, action) in (("Primitive", Primitive()), ("TakahashiImada", TakahashiImada()))
        s_a = System(NoPotential(), U_aziz; dim = 3, N = 4, M = 8, β = 0.2, L = 8.5, λ = 6.0596, action, seed = 701)
        s_t = System(NoPotential(), U_tab; dim = 3, N = 4, M = 8, β = 0.2, L = 8.5, λ = 6.0596, action, seed = 702)
        m_a = (Displace(0.8), Reshape(4), Permute(4))
        m_t = (Displace(0.8), Reshape(4), Permute(4))
        thermalise!(s_a, m_a; steps = 20_000)
        thermalise!(s_t, m_t; steps = 20_000)
        o_a = (ThermodynamicEnergy(s_a), CentroidVirialEnergy(s_a))
        o_t = (ThermodynamicEnergy(s_t), CentroidVirialEnergy(s_t))
        measure!(s_a, m_a, o_a; steps = 100_000, every = 10)
        measure!(s_t, m_t, o_t; steps = 100_000, every = 10)
        Ea, σa = estimate(o_a[1])
        Et, σt = estimate(o_t[1])
        CVa, σcva = estimate(o_a[2])
        CVt, σcvt = estimate(o_t[2])
        @info "Tabulated vs Aziz ($act_name)" Ea σa Et σt CVa σcva CVt σcvt
        # Tabulated vs Aziz ThermodynamicEnergy and CentroidVirialEnergy agree within 3.5 sigma
        @test abs(Et - Ea) < 3.5 * hypot(σt, σa)
        @test abs(CVt - CVa) < 3.5 * hypot(σcvt, σcva)
        # Tabulated CentroidVirialEnergy agrees with Tabulated ThermodynamicEnergy
        @test abs(CVt - Et) < 3.5 * hypot(σcvt, σt)
    end
end

@testset "KernelEx(CPU()) and CheckerboardEx(CPU()) with TabulatedPairPotential" begin
    aziz = AzizPotential()
    r_tab = collect(range(0.0, 6.0; length = 401))
    V_tab = TabulatedPairPotential(r_tab, [pair_potential(aziz, r) for r in r_tab])
    U_tab = PrimitivePairInteraction(V_tab; rmax = 4.0, cutoff = CutoffMode.ShiftedForce)

    # KernelEx(CPU()) matches KernelEx(HostLoop()) identically on the same seed
    host_ex = KernelEx(HostLoop(); layout = ChainLast())
    ka_ex = KernelEx(KernelAbstractions.CPU(); layout = ChainLast(), lanes_per_chain = 1)
    s_h = System(NoPotential(), U_tab; dim = 3, N = 4, M = 6, β = 0.2, L = 9.0, λ = 6.0596, seed = 801)
    s_k = System(NoPotential(), U_tab; dim = 3, N = 4, M = 6, β = 0.2, L = 9.0, λ = 6.0596, seed = 801)
    moves = (Displace(0.8), Reshape(3), Permute(3))
    r_h = Replicas(s_h, moves; count = 2, executor = host_ex)
    r_k = Replicas(s_k, moves; count = 2, executor = ka_ex)
    thermalise!(r_h; steps = 50, executor = host_ex)
    thermalise!(r_k; steps = 50, executor = ka_ex)
    o_h = (ThermodynamicEnergy(s_h), CentroidVirialEnergy(s_h))
    o_k = (ThermodynamicEnergy(s_k), CentroidVirialEnergy(s_k))
    measure!(r_h, o_h; steps = 100, every = 5, executor = host_ex)
    measure!(r_k, o_k; steps = 100, every = 5, executor = ka_ex)
    @test first(estimate(o_h[1])) ≈ first(estimate(o_k[1])) rtol = 1.0e-12
    @test first(estimate(o_h[2])) ≈ first(estimate(o_k[2])) rtol = 1.0e-12

    # CheckerboardEx(CPU()) runs cleanly and preserves invariants (requires L > 4 * rmax)
    cb_ex = CheckerboardEx(KernelAbstractions.CPU())
    s_cb = System(NoPotential(), U_tab; dim = 3, N = 6, M = 6, β = 0.2, L = 17.0, λ = 6.0596, seed = 802)
    r_cb = Replicas(s_cb, (Displace(0.8), Reshape(3)); count = 1, executor = cb_ex)
    thermalise!(r_cb; steps = 20, executor = cb_ex)
    o_cb = (ThermodynamicEnergy(s_cb), CentroidVirialEnergy(s_cb))
    measure!(r_cb, o_cb; steps = 40, every = 5, executor = cb_ex)
    @test isfinite(first(estimate(o_cb[1])))
    @test isfinite(first(estimate(o_cb[2])))
    check_invariants(s_cb)
end

@testset "read_lammps_table round-trip and error handling" begin
    aziz = AzizPotential()
    rgrid = collect(range(1.0, 6.0; length = 201))
    buf = IOBuffer()
    println(buf, "# LAMMPS pair_style table generated for test")
    println(buf, "")
    println(buf, "FIRST_SECTION")
    println(buf, "N 4 R 1.0 4.0 EQ 2.0 FPRIME -1.0 0.0")
    println(buf, "")
    println(buf, "1 1.0 10.0 -5.0")
    println(buf, "2 2.0 2.0 -2.0")
    println(buf, "3 3.0 0.5 -0.5")
    println(buf, "4 4.0 0.0 0.0")
    println(buf, "")
    println(buf, "# Second section: Aziz HFDHE2")
    println(buf, "AZIZ_HE4")
    println(buf, "N $(length(rgrid)) R $(rgrid[1]) $(rgrid[end])")
    println(buf, "")
    for (i, r) in enumerate(rgrid)
        v = pair_potential(aziz, r)
        f = -pair_potential_derivative(aziz, r)
        println(buf, "$i $r $v $f")
    end
    table_str = String(take!(buf))

    # Default reads first section
    V1 = read_lammps_table(IOBuffer(table_str))
    @test pair_potential(V1, 2.0) ≈ 2.0 atol = 1.0e-14

    # Named section reads second section and matches AzizPotential
    V_aziz_io = read_lammps_table(IOBuffer(table_str); section = "AZIZ_HE4", core = 0.25)
    @test core_radius(V_aziz_io) == 0.25
    for r in (2.2, 2.9673, 4.0, 5.5)
        @test pair_potential(V_aziz_io, r) ≈ pair_potential(aziz, r) atol = 1.0e-4
        @test pair_potential_derivative(V_aziz_io, r) ≈ pair_potential_derivative(aziz, r) atol = 1.0e-2
    end

    # File path round-trip
    mktempdir() do dir
        path = joinpath(dir, "aziz.table")
        write(path, table_str)
        V_file = read_lammps_table(path; section = "AZIZ_HE4")
        @test pair_potential(V_file, 2.9673) ≈ pair_potential(V_aziz_io, 2.9673) atol = 1.0e-14
    end

    # Error handling
    @test_throws ArgumentError read_lammps_table(IOBuffer(table_str); section = "NONEXISTENT")
    @test_throws ArgumentError read_lammps_table("/nonexistent/path/to/table.txt")
    @test_throws ArgumentError read_lammps_table(IOBuffer("# only comments\n\n"))
    @test_throws ArgumentError read_lammps_table(IOBuffer("SEC\nR 1.0 4.0\n1 1.0 0.0 0.0\n")) # missing N
    @test_throws ArgumentError read_lammps_table(IOBuffer("SEC\nN 3 R 1.0 3.0\n1 1.0 0.0 0.0\n2 2.0 0.0 0.0\n3 3.0 0.0 0.0\n")) # N < 4
    @test_throws ArgumentError read_lammps_table(IOBuffer("SEC\nN 4 BADKEY 1\n1 1.0 0.0 0.0\n2 2.0 0.0 0.0\n3 3.0 0.0 0.0\n4 4.0 0.0 0.0\n"))
    @test_throws ArgumentError read_lammps_table(IOBuffer("SEC\nN 4 R 4.0 1.0\n1 1.0 0.0 0.0\n2 2.0 0.0 0.0\n3 3.0 0.0 0.0\n4 4.0 0.0 0.0\n")) # invalid R bounds
    @test_throws ArgumentError read_lammps_table(IOBuffer("SEC\nN 4\n1 1.0 0.0 0.0\n2 2.0 0.0 0.0\n")) # truncated rows
    @test_throws ArgumentError read_lammps_table(IOBuffer("SEC\nN 4\n1 1.0 0.0\n2 2.0 0.0 0.0\n3 3.0 0.0 0.0\n4 4.0 0.0 0.0\n")) # < 4 columns
    @test_throws ArgumentError read_lammps_table(IOBuffer("SEC\nN 4\n1 abc 0.0 0.0\n2 2.0 0.0 0.0\n3 3.0 0.0 0.0\n4 4.0 0.0 0.0\n")) # non-numeric
end
