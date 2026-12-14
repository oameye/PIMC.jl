# Coverage-matrix completeness test (#146 N6):
# Systematically exercises representative instances of every:
#   1. (action, ensemble, interaction, cache_pairs) System construction + check_invariants
#   2. (move, action, ensemble, interaction) thermalise! + check_invariants across all 8 moves
#   3. (observable, action, ensemble, interaction) construct + observe!/measure! + readout across all 17 observables
#   4. (executor, cache_pairs) across SerialEx, ThreadedEx, KernelEx(HostLoop()), KernelEx(CPU()),
#      KernelEx(CPU(); lanes_per_chain = 4), CheckerboardEx(HostLoop()), CheckerboardEx(CPU()),
#      Tempering, TemperingBatch, and anneal!
#
# Every cell must either succeed cleanly with valid invariants or throw ArgumentError at the
# API boundary. MethodError, BoundsError, UndefVarError, InexactError, or invariant failures
# are always test failures. Public API only.

using PIMC, Test, KernelAbstractions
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

# Representative interactions exercised across all 4 (action x ensemble) combinations with
# every move and observable: periodic non-interacting and trapped coupled-force interacting.
const FULL_AXES_INTERACTIONS = Set(("NoInteraction", "HarmonicInteraction"))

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

function make_moves()
    return (
        ("Displace", () -> Displace(0.5)),
        ("MultiTryDisplace", () -> MultiTryDisplace(0.5; trials = 3)),
        ("EventChainDisplace", () -> EventChainDisplace(0.5)),
        ("Reshape", () -> Reshape(3)),
        ("Permute", () -> Permute(3)),
        ("OpenClose", () -> OpenClose(3; sector_weight = 0.5)),
        ("AdvanceRecede", () -> AdvanceRecede(2)),
        ("Swap", () -> Swap(3)),
    )
end

function make_observables(s, moves)
    return (
        ("ThermodynamicEnergy", () -> ThermodynamicEnergy(s), o -> estimate(o)),
        ("VirialEnergy", () -> VirialEnergy(s), o -> estimate(o)),
        ("CentroidVirialEnergy", () -> CentroidVirialEnergy(s), o -> estimate(o)),
        ("Density", () -> Density(s; nbins = 8), o -> distribution(o)),
        ("PairDistance", () -> PairDistance(s; nbins = 8, rmax = 2.0), o -> (estimate(o), distribution(o))),
        ("PairCorrelation", () -> PairCorrelation(s; nbins = 8, rmax = 2.0), o -> distribution(o)),
        ("StructureFactor", () -> StructureFactor(s; nmax = 1), o -> distribution(o)),
        ("DensityITCF", () -> DensityITCF(s; nmax = 1), o -> distribution(o)),
        ("PermutationCycles", () -> PermutationCycles(s), o -> (estimate(o), distribution(o))),
        ("WindingNumber", () -> WindingNumber(s; wmax = 2), o -> (estimate(o), distribution(o))),
        ("WindingSuperfluidFraction", () -> WindingSuperfluidFraction(s), o -> estimate(o)),
        ("RotationalSuperfluidFraction", () -> RotationalSuperfluidFraction(s; rmax = 2.0), o -> (estimate(o), distribution(o))),
        ("ParticleNumber", () -> ParticleNumber(s), o -> (estimate(o), distribution(o))),
        ("Compressibility", () -> Compressibility(s), o -> estimate(o)),
        ("GreensFunction", () -> GreensFunction(s, moves; nmax = 1), o -> distribution(o)),
        ("OneBodyDensityMatrix", () -> OneBodyDensityMatrix(s, moves; nbins = 8, rmax = 2.0), o -> distribution(o)),
        ("CondensateFraction", () -> CondensateFraction(s, moves), o -> estimate(o)),
        ("RegionDensityMatrix", () -> RegionDensityMatrix(s, moves, Cells(4)), o -> distribution(o)),
    )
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
    moves_spec = make_moves()
    for spec in MATRIX_INTERACTIONS
        Up = PREPARED_INTERACTIONS[spec.name]
        ae_pairs = spec.name in FULL_AXES_INTERACTIONS ?
            [(a, e) for a in ACTIONS for e in ENSEMBLES] :
            [(ACTIONS[1], ENSEMBLES[1])]
        for ((aname, action), (ename, ensemble)) in ae_pairs
            base_ok = classify(() -> build_system(spec, Up, action, ensemble; seed = 23))
            base_ok === :ok || continue
            for cache_pairs in (true, false), (mname, mk_move) in moves_spec
                res = classify() do
                    s = build_system(spec, Up, action, ensemble; cache_pairs, seed = 23)
                    m = mk_move()
                    thermalise!(s, (m,); steps = 20)
                    @assert check_invariants(s) "invariants failed after $mname"
                end
                if res !== :ok && res !== :argerr
                    @error "Unexpected error in move cell" move = mname action = aname ensemble = ename interaction = spec.name cache_pairs exception = res
                end
                @test res === :ok || res === :argerr
            end
            wres = classify() do
                s = build_system(spec, Up, action, ensemble; cache_pairs = false, seed = 29)
                thermalise!(s, (OpenClose(3; sector_weight = 0.8), AdvanceRecede(2), Swap(3)); steps = 20)
                @assert check_invariants(s) "invariants failed after worm moves"
            end
            if wres !== :ok && wres !== :argerr
                @error "Unexpected error in worm move combination" action = aname ensemble = ename interaction = spec.name exception = wres
            end
            @test wres === :ok || wres === :argerr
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

            oc = OpenClose(3; sector_weight = 0.8)
            moves = (Displace(0.5), Reshape(3), oc)
            mtry = classify(() -> thermalise!(s, moves; steps = 10))
            if mtry === :argerr
                moves = (Displace(0.5), Reshape(3))
                thermalise!(s, moves; steps = 10)
            elseif mtry !== :ok
                @error "Unexpected error in pre-observation thermalise!" action = aname ensemble = ename interaction = spec.name exception = mtry
                @test false
                continue
            end

            # Exercise measure! once per system on ThermodynamicEnergy, then exercise
            # construct + observe! + readout for every observable without recompiling sweep! 17 times.
            e_obs = ThermodynamicEnergy(s)
            mres = classify() do
                measure!(s, moves, (e_obs,); steps = 10, every = 2)
                @assert check_invariants(s) "invariants failed after measure!"
            end
            if mres !== :ok && mres !== :argerr
                @error "Unexpected error in measure!" action = aname ensemble = ename interaction = spec.name exception = mres
            end
            @test mres === :ok || mres === :argerr

            for (oname, mk_obs, readout) in make_observables(s, moves)
                res = classify() do
                    o = mk_obs()
                    observe!(o, s)
                    rres = classify(() -> readout(o))
                    rres === :ok || rres === :argerr || throw(rres)
                end
                if res !== :ok && res !== :argerr
                    @error "Unexpected error in observable cell" observable = oname action = aname ensemble = ename interaction = spec.name exception = res
                end
                @test res === :ok || res === :argerr
            end
        end
    end
end

@testset "4. (executor, cache_pairs)" begin
    executors = (
        ("SerialEx", SerialEx()),
        ("ThreadedEx", ThreadedEx()),
        ("KernelEx_HostLoop", KernelEx(HostLoop())),
        ("KernelEx_CPU", KernelEx(CPU())),
        ("KernelEx_CPU_lanes4", KernelEx(CPU(); lanes_per_chain = 4)),
        ("CheckerboardEx_HostLoop", CheckerboardEx(HostLoop(); ncells = 4)),
        ("CheckerboardEx_CPU", CheckerboardEx(CPU(); ncells = 4)),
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

        # TemperingBatch (KernelEx HostLoop & CPU)
        for (exname, ex) in (("KernelEx_HostLoop", KernelEx(HostLoop())), ("KernelEx_CPU", KernelEx(CPU())))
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

        # anneal! (KernelEx HostLoop & CPU)
        for (exname, ex) in (("KernelEx_HostLoop", KernelEx(HostLoop())), ("KernelEx_CPU", KernelEx(CPU())))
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
