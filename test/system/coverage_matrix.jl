# Coverage-matrix completeness test (#146 N6):
# Systematically exercises representative instances of every:
#   1. (action, ensemble, interaction, cache_pairs) System construction + check_invariants
#   2. (move, action, ensemble, interaction) thermalise! + check_invariants across all 8 moves
#   3. (observable, action, ensemble, interaction) construct + observe!/measure! + readout across all 17 observables
#   4. (executor, cache_pairs) across SerialEx, ThreadedEx, KernelEx(HostLoop()),
#      CheckerboardEx(HostLoop()), Tempering, TemperingBatch, and anneal!
#      (KernelAbstractions.CPU() backend parity is tested in test/gpu/.)
#
# Every cell must either succeed cleanly with valid invariants or throw ArgumentError at the
# API boundary. MethodError, BoundsError, UndefVarError, InexactError, or invariant failures
# are always test failures. Public API only.

using PIMC, Test
using PIMC: HostLoop, check_invariants, observe!, pair_potential, prepare_interaction

const ACTIONS = (
    ("Primitive", Primitive()),
    ("TakahashiImada", TakahashiImada()),
    ("Chin", Chin()),
)

const ENSEMBLES = (
    ("Canonical", Canonical()),
    ("GrandCanonical", GrandCanonical(0.5; capacity = 6)),
)

const MATRIX_INTERACTIONS = let
    r_tab = collect(range(0.0, 4.0; length = 33))
    tab = TabulatedPairPotential(r_tab, [pair_potential(AzizPotential(), r) for r in r_tab])
    (
        (name = "NoInteraction", U = NoInteraction(), dim = 2, V = NoPotential(), L = 6.0, β = 1.0, λ = 0.5),
        (name = "HarmonicInteraction", U = HarmonicInteraction(0.5), dim = 2, V = HarmonicTrap(1.0), L = 10.0, β = 1.0, λ = 0.5),
        (name = "ContactInteraction", U = ContactInteraction(1.0; rmax = 1.5, ngrid = 8), dim = 2, V = NoPotential(), L = 6.0, β = 1.0, λ = 0.5),
        (name = "LiebLinigerInteraction", U = LiebLinigerInteraction(2.0), dim = 1, V = NoPotential(), L = 6.0, β = 1.0, λ = 0.5),
        (name = "HardRodInteraction", U = HardRodInteraction(0.3), dim = 1, V = NoPotential(), L = 6.0, β = 1.0, λ = 0.5),
        (name = "InverseSquareInteraction", U = InverseSquareInteraction(1.0), dim = 2, V = HarmonicTrap(1.0), L = 10.0, β = 1.0, λ = 0.5),
        (name = "ScaledInteraction", U = ScaledInteraction(HarmonicInteraction(0.5), 0.5), dim = 2, V = HarmonicTrap(1.0), L = 10.0, β = 1.0, λ = 0.5),
        (name = "PrimitivePairInteraction_Hard", U = PrimitivePairInteraction(AzizPotential(); rmax = 3.0), dim = 3, V = NoPotential(), L = 9.0, β = 0.5, λ = 6.0596),
        (name = "PrimitivePairInteraction_ShiftedForce", U = PrimitivePairInteraction(AzizPotential(); rmax = 3.0, cutoff = CutoffMode.ShiftedForce), dim = 3, V = NoPotential(), L = 9.0, β = 0.5, λ = 6.0596),
        (name = "PairPotentialInteraction_Hard", U = PairPotentialInteraction(AzizPotential(); rmax = 3.0, ngrid = 8, nangle = 4, nsquare = 2), dim = 3, V = NoPotential(), L = 9.0, β = 0.5, λ = 6.0596),
        (name = "PairPotentialInteraction_ShiftedForce", U = PairPotentialInteraction(AzizPotential(); rmax = 3.0, ngrid = 8, nangle = 4, nsquare = 2, cutoff = CutoffMode.ShiftedForce), dim = 3, V = NoPotential(), L = 9.0, β = 0.5, λ = 6.0596),
        (name = "EwaldCoulombInteraction", U = EwaldCoulombInteraction(1.0; tol = 1.0e-4), dim = 3, V = NoPotential(), L = 6.0, β = 1.0, λ = 0.5),
        (name = "EwaldDipolarInteraction", U = EwaldDipolarInteraction(0.5; rcore = 0.3, tol = 1.0e-4), dim = 3, V = NoPotential(), L = 6.0, β = 1.0, λ = 0.5),
        (name = "TabulatedPairPotential", U = PrimitivePairInteraction(tab; rmax = 3.0, cutoff = CutoffMode.ShiftedForce), dim = 3, V = NoPotential(), L = 9.0, β = 0.5, λ = 6.0596),
        (name = "HardCorePotential", U = PairPotentialInteraction(HardCorePotential(0.3); rmax = 1.5, ngrid = 8, nangle = 4, nsquare = 2), dim = 2, V = NoPotential(), L = 6.0, β = 1.0, λ = 0.5),
    )
end

# Representative interactions exercised across all (action x ensemble) combinations and both
# cache_pairs settings with every move: periodic non-interacting, trapped coupled-force, and short-range.
const FULL_AXES_INTERACTIONS = Set(("NoInteraction", "HarmonicInteraction"))
const BOTH_CACHE_INTERACTIONS = Set(("NoInteraction", "HarmonicInteraction", "ContactInteraction"))

const M_MATRIX = 6
const N_MATRIX = 3

function build_system(spec, U, action, ensemble; cache_pairs::Bool = true, seed::Int = 17)
    return System(
        spec.V, U;
        N = N_MATRIX, M = M_MATRIX, β = spec.β, L = spec.L, dim = spec.dim, λ = spec.λ,
        action, ensemble, cache_pairs, seed,
    )
end

"""Run `f()` and return `:ok` on success, `:argerr` on `ArgumentError`, or the unexpected exception."""
function classify(f)
    try
        f()
        return :ok
    catch e
        e isa ArgumentError && return :argerr
        return e
    end
end

function make_canonical_bundle()
    return (Displace(0.5), MultiTryDisplace(0.5; trials = 3), Reshape(3), Permute(3))
end

function make_worm_bundle()
    return (OpenClose(3; sector_weight = 0.8), AdvanceRecede(2), Swap(3))
end

function make_gc_bundle()
    return (
        Displace(0.5), MultiTryDisplace(0.5; trials = 3), Reshape(3), Permute(3),
        OpenClose(3; sector_weight = 0.8), AdvanceRecede(2), Swap(3),
    )
end

function exercise_observable_obj(s, o)
    observe!(o, s)
    if hasmethod(estimate, Tuple{typeof(o)})
        r = classify(() -> estimate(o))
        r === :ok || r === :argerr || throw(r)
    end
    if hasmethod(distribution, Tuple{typeof(o)})
        r = classify(() -> distribution(o))
        r === :ok || r === :argerr || throw(r)
    end
    return nothing
end

function check_observable_cell(oname, make_obs, s, aname, ename, sname)
    res = classify() do
        o = make_obs()
        exercise_observable_obj(s, o)
    end
    if res !== :ok && res !== :argerr
        @error "Unexpected error in observable cell" observable = oname action = aname ensemble = ename interaction = sname exception = res
    end
    @test res === :ok || res === :argerr
    return nothing
end

# Prepare each interaction once at its matrix time step to avoid rebuilding pair tables across
# actions, ensembles, and cache_pairs variants.
const PREPARED_INTERACTIONS = Dict(
    spec.name => prepare_interaction(spec.U, spec.dim, spec.β / M_MATRIX, spec.λ, spec.L)
        for spec in MATRIX_INTERACTIONS
)

@testset "1. (action, ensemble, interaction, cache_pairs) construction" begin
    for spec in MATRIX_INTERACTIONS
        Up = PREPARED_INTERACTIONS[spec.name]
        for (aname, action) in ACTIONS, (ename, ensemble) in ENSEMBLES, cache_pairs in (true, false)
            U_arg = (aname == "Primitive" && ename == "Canonical" && cache_pairs) ? spec.U : Up
            res = classify() do
                s = build_system(spec, U_arg, action, ensemble; cache_pairs)
                @assert check_invariants(s) "invariants failed after construction"
            end
            if res !== :ok && res !== :argerr
                @error "Unexpected error in System construction" aname ename interaction = spec.name cache_pairs exception = res
            end
            @test res === :ok || res === :argerr
        end
    end
end

@testset "2. (move, action, ensemble, interaction)" begin
    for spec in MATRIX_INTERACTIONS
        Up = PREPARED_INTERACTIONS[spec.name]
        ae_pairs = spec.name in FULL_AXES_INTERACTIONS ?
            [(a, e) for a in ACTIONS for e in ENSEMBLES] :
            [(ACTIONS[1], ENSEMBLES[1])]
        for ((aname, action), (ename, ensemble)) in ae_pairs
            base_ok = classify(() -> build_system(spec, Up, action, ensemble; seed = 23))
            base_ok === :ok || continue
            cp_list = spec.name in BOTH_CACHE_INTERACTIONS ? (true, false) : (true,)
            is_gc = ensemble isa GrandCanonical
            for cache_pairs in cp_list
                # Exercise compatible moves together in one thermalise! specialization per bundle;
                # if a bundle throws ArgumentError, fall back to individual moves so no unexpected
                # error can hide behind another move's boundary rejection.
                bundle_specs = is_gc ?
                    (
                        ("gc_all", make_gc_bundle, 40),
                        ("EventChainDisplace", () -> (EventChainDisplace(0.5), OpenClose(3; sector_weight = 0.8)), 20),
                        ("canonical_no_oc", make_canonical_bundle, 10),
                    ) :
                    (
                        ("canonical_bundle", make_canonical_bundle, 40),
                        ("EventChainDisplace", () -> (EventChainDisplace(0.5),), 20),
                        ("worm_bundle", make_worm_bundle, 30),
                    )
                for (bname, mk_bundle, steps) in bundle_specs
                    res = classify() do
                        s = build_system(spec, Up, action, ensemble; cache_pairs, seed = 23)
                        thermalise!(s, mk_bundle(); steps)
                        @assert check_invariants(s) "invariants failed after $bname"
                    end
                    if res !== :ok && res !== :argerr
                        @error "Unexpected error in move bundle" bundle = bname action = aname ensemble = ename interaction = spec.name cache_pairs exception = res
                    end
                    @test res === :ok || res === :argerr
                    if res === :argerr && bname != "canonical_no_oc" && bname != "EventChainDisplace"
                        for m in collect(Any, mk_bundle())
                            ires = classify() do
                                s = build_system(spec, Up, action, ensemble; cache_pairs, seed = 23)
                                thermalise!(s, (m,); steps = 10)
                                @assert check_invariants(s) "invariants failed after $(typeof(m))"
                            end
                            if ires !== :ok && ires !== :argerr
                                @error "Unexpected error in move cell" move = typeof(m) action = aname ensemble = ename interaction = spec.name cache_pairs exception = ires
                            end
                            @test ires === :ok || ires === :argerr
                        end
                    end
                end
            end
        end
    end
end

@testset "3. (observable, action, ensemble, interaction)" begin
    for spec in MATRIX_INTERACTIONS
        Up = PREPARED_INTERACTIONS[spec.name]
        ae_pairs = spec.name in FULL_AXES_INTERACTIONS ?
            [(a, e) for a in ACTIONS for e in ENSEMBLES] :
            [(ACTIONS[1], ENSEMBLES[1])]
        for ((aname, action), (ename, ensemble)) in ae_pairs
            local s
            base_ok = classify() do
                s = build_system(spec, Up, action, ensemble; cache_pairs = true, seed = 31)
            end
            base_ok === :ok || continue

            # Reuse move-bundle tuple types compiled in Section 2 to avoid redundant sweep! compiles.
            moves = ensemble isa GrandCanonical ? make_gc_bundle() : make_worm_bundle()
            mtry = classify(() -> thermalise!(s, moves; steps = 10))
            if mtry === :argerr
                moves = make_canonical_bundle()
                thermalise!(s, moves; steps = 10)
            elseif mtry !== :ok
                @error "Unexpected error in pre-observation thermalise!" action = aname ensemble = ename interaction = spec.name exception = mtry
                @test false
                continue
            end

            # Exercise measure! once per system on ThermodynamicEnergy, then exercise
            # construct + observe! + readout for every observable without recompiling sweep! 18 times.
            e_obs = ThermodynamicEnergy(s)
            mres = classify() do
                measure!(s, moves, (e_obs,); steps = 10, every = 2)
                @assert check_invariants(s) "invariants failed after measure!"
            end
            if mres !== :ok && mres !== :argerr
                @error "Unexpected error in measure!" action = aname ensemble = ename interaction = spec.name exception = mres
            end
            @test mres === :ok || mres === :argerr

            check_observable_cell("ThermodynamicEnergy", () -> ThermodynamicEnergy(s), s, aname, ename, spec.name)
            check_observable_cell("VirialEnergy", () -> VirialEnergy(s), s, aname, ename, spec.name)
            check_observable_cell("CentroidVirialEnergy", () -> CentroidVirialEnergy(s), s, aname, ename, spec.name)
            check_observable_cell("Density", () -> Density(s; nbins = 8), s, aname, ename, spec.name)
            check_observable_cell("PairDistance", () -> PairDistance(s; nbins = 8, rmax = 2.0), s, aname, ename, spec.name)
            check_observable_cell("PairCorrelation", () -> PairCorrelation(s; nbins = 8, rmax = 2.0), s, aname, ename, spec.name)
            check_observable_cell("StructureFactor", () -> StructureFactor(s; nmax = 1), s, aname, ename, spec.name)
            check_observable_cell("DensityITCF", () -> DensityITCF(s; nmax = 1), s, aname, ename, spec.name)
            check_observable_cell("PermutationCycles", () -> PermutationCycles(s), s, aname, ename, spec.name)
            check_observable_cell("WindingNumber", () -> WindingNumber(s; wmax = 2), s, aname, ename, spec.name)
            check_observable_cell("WindingSuperfluidFraction", () -> WindingSuperfluidFraction(s), s, aname, ename, spec.name)
            check_observable_cell("RotationalSuperfluidFraction", () -> RotationalSuperfluidFraction(s; rmax = 2.0), s, aname, ename, spec.name)
            check_observable_cell("ParticleNumber", () -> ParticleNumber(s), s, aname, ename, spec.name)
            check_observable_cell("Compressibility", () -> Compressibility(s), s, aname, ename, spec.name)
            check_observable_cell("GreensFunction", () -> GreensFunction(s, moves; nmax = 1), s, aname, ename, spec.name)
            check_observable_cell("OneBodyDensityMatrix", () -> OneBodyDensityMatrix(s, moves; nbins = 8, rmax = 2.0), s, aname, ename, spec.name)
            check_observable_cell("CondensateFraction", () -> CondensateFraction(s, moves), s, aname, ename, spec.name)
            check_observable_cell("RegionDensityMatrix", () -> RegionDensityMatrix(s, moves, Cells(4)), s, aname, ename, spec.name)
        end
    end
end

@testset "4. (executor, cache_pairs)" begin
    executors = (
        ("SerialEx", SerialEx()),
        ("ThreadedEx", ThreadedEx()),
        ("KernelEx_HostLoop", KernelEx(HostLoop())),
        ("CheckerboardEx_HostLoop", CheckerboardEx(HostLoop(); ncells = 4)),
    )

    for cache_pairs in (true, false)
        moves = (Displace(0.5), Reshape(3))
        for (exname, ex) in executors
            res = classify() do
                s = System(NoPotential(), NoInteraction(); N = 4, M = M_MATRIX, β = 1.0, L = 6.0, dim = 2, cache_pairs, seed = 41)
                r = Replicas(s, moves; count = 2, executor = ex)
                thermalise!(r; steps = 10, executor = ex)
                obs = (ThermodynamicEnergy(s),)
                measure!(r, obs; steps = 10, every = 2, executor = ex)
                estimate(obs[1])
                @assert check_invariants(r) "invariants failed for $exname"
            end
            if res !== :ok && res !== :argerr
                @error "Unexpected error in executor cell" executor = exname cache_pairs exception = res
            end
            @test res === :ok || res === :argerr
        end

        # Interacting contact gas on HostLoop executors (cached and uncached pairs).
        U_contact = PREPARED_INTERACTIONS["ContactInteraction"]
        for (exname, ex) in (
                ("KernelEx_HostLoop_Contact", KernelEx(HostLoop())),
                ("CheckerboardEx_HostLoop_Contact", CheckerboardEx(HostLoop(); ncells = 4)),
            )
            res = classify() do
                s = System(NoPotential(), U_contact; N = 4, M = M_MATRIX, β = 1.0, L = 6.0, dim = 2, cache_pairs, seed = 43)
                r = Replicas(s, moves; count = 2, executor = ex)
                thermalise!(r; steps = 10, executor = ex)
                obs = (ThermodynamicEnergy(s),)
                measure!(r, obs; steps = 10, every = 2, executor = ex)
                estimate(obs[1])
                @assert check_invariants(r) "invariants failed for $exname"
            end
            if res !== :ok && res !== :argerr
                @error "Unexpected error in contact executor cell" executor = exname cache_pairs exception = res
            end
            @test res === :ok || res === :argerr
        end

        # Tempering (SerialEx and ThreadedEx)
        for (exname, ex) in (("SerialEx", SerialEx()), ("ThreadedEx", ThreadedEx()))
            res = classify() do
                s1 = System(HarmonicTrap(1.0), HarmonicInteraction(0.5); N = 2, M = M_MATRIX, β = 0.8, L = 10.0, cache_pairs, seed = 51)
                s2 = System(HarmonicTrap(1.0), HarmonicInteraction(0.5); N = 2, M = M_MATRIX, β = 1.2, L = 10.0, cache_pairs, seed = 52)
                t = Tempering([s1, s2], moves)
                thermalise!(t; steps = 10, swap_every = 5, executor = ex)
                obs = [(ThermodynamicEnergy(s1),), (ThermodynamicEnergy(s2),)]
                measure!(t, obs; steps = 10, every = 2, swap_every = 5, executor = ex)
                estimate(obs[1][1])
                estimate(obs[2][1])
                @assert check_invariants(t[1]) && check_invariants(t[2])
            end
            if res !== :ok && res !== :argerr
                @error "Unexpected error in Tempering cell" executor = exname cache_pairs exception = res
            end
            @test res === :ok || res === :argerr
        end

        # TemperingBatch (KernelEx HostLoop)
        for (exname, ex) in (("KernelEx_HostLoop", KernelEx(HostLoop())),)
            res = classify() do
                s = System(NoPotential(), NoInteraction(); N = 3, M = M_MATRIX, β = 1.0, L = 6.0, dim = 2, cache_pairs, seed = 53)
                tb = TemperingBatch(s, moves, [0.8, 1.2]; ladders = 2, executor = ex)
                thermalise!(tb; steps = 10, swap_every = 5, executor = ex)
                obs = [(ThermodynamicEnergy(s),), (ThermodynamicEnergy(s),)]
                measure!(tb, obs; steps = 10, every = 2, swap_every = 5, executor = ex)
                estimate(obs[1][1])
                estimate(obs[2][1])
            end
            if res !== :ok && res !== :argerr
                @error "Unexpected error in TemperingBatch cell" executor = exname cache_pairs exception = res
            end
            @test res === :ok || res === :argerr
        end

        # anneal! (KernelEx HostLoop)
        for (exname, ex) in (("KernelEx_HostLoop", KernelEx(HostLoop())),)
            res = classify() do
                s = System(NoPotential(), NoInteraction(); N = 3, M = M_MATRIX, β = 1.0, L = 6.0, dim = 2, cache_pairs, seed = 55)
                r = Replicas(s, moves; count = 4, executor = ex)
                anneal!(r, [1.0, 1.2, 1.4]; steps_per_stage = 5, thermalise_initial = 5, executor = ex)
                @assert check_invariants(r) "invariants failed after anneal!"
            end
            if res !== :ok && res !== :argerr
                @error "Unexpected error in anneal! cell" executor = exname cache_pairs exception = res
            end
            @test res === :ok || res === :argerr
        end
    end
end
