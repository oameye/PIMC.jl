# Coverage-matrix completeness test (#146 N6):
# Systematically exercises one representative of every prepared interaction type across:
#   1. (action, ensemble, interaction, cache_pairs) System construction + check_invariants
#   2. (move, action, ensemble, interaction) thermalise! + check_invariants across all 8 moves
#   3. (observable, action, ensemble, interaction) construct + observe!/measure! + readout across all 18 observables
# (Executor coverage lives in system/replicas.jl, system/tempering.jl, moves/chains*.jl,
#  moves/checkerboard.jl, moves/sparse_pairs.jl, moves/tempering_batch.jl, moves/population_annealing.jl,
#  and test/gpu/.)
#
# Every cell must either succeed cleanly with valid invariants or throw ArgumentError at the
# API boundary. MethodError, BoundsError, UndefVarError, InexactError, or invariant failures
# are always test failures. Public API only.

using PathIntegralMonteCarlo, Test
using PathIntegralMonteCarlo: check_invariants, observe!, prepare_interaction

const ACTIONS = (
    ("Primitive", Primitive()),
    ("TakahashiImada", TakahashiImada()),
    ("Chin", Chin()),
)

const ENSEMBLES = (
    ("Canonical", Canonical()),
    ("GrandCanonical", GrandCanonical(0.5; capacity = 6)),
)

# One representative per distinct prepared interaction type (additional cutoff and potential
# variants are exercised in pair_potential_propagator.jl, tabulated_pair_potential.jl,
# centroid_virial.jl, and propagator_virial.jl).
const MATRIX_INTERACTIONS = (
    (name = "NoInteraction", U = NoInteraction(), dim = 2, V = NoPotential(), L = 6.0, β = 1.0, λ = 0.5),
    (name = "HarmonicInteraction", U = HarmonicInteraction(0.5), dim = 2, V = HarmonicTrap(1.0), L = 10.0, β = 1.0, λ = 0.5),
    (name = "ContactInteraction", U = ContactInteraction(1.0; rmax = 1.5, ngrid = 8), dim = 2, V = NoPotential(), L = 6.0, β = 1.0, λ = 0.5),
    (name = "LiebLinigerInteraction", U = LiebLinigerInteraction(2.0), dim = 1, V = NoPotential(), L = 6.0, β = 1.0, λ = 0.5),
    (name = "HardRodInteraction", U = HardRodInteraction(0.3), dim = 1, V = NoPotential(), L = 6.0, β = 1.0, λ = 0.5),
    (name = "InverseSquareInteraction", U = InverseSquareInteraction(1.0), dim = 2, V = HarmonicTrap(1.0), L = 10.0, β = 1.0, λ = 0.5),
    (name = "ScaledInteraction", U = ScaledInteraction(HarmonicInteraction(0.5), 0.5), dim = 2, V = HarmonicTrap(1.0), L = 10.0, β = 1.0, λ = 0.5),
    (name = "PrimitivePairInteraction", U = PrimitivePairInteraction(AzizPotential(); rmax = 3.0, cutoff = CutoffMode.ShiftedForce), dim = 3, V = NoPotential(), L = 9.0, β = 0.5, λ = 6.0596),
    (name = "PairPotentialInteraction", U = PairPotentialInteraction(AzizPotential(); rmax = 3.0, ngrid = 8, nangle = 4, nsquare = 2, cutoff = CutoffMode.ShiftedForce), dim = 3, V = NoPotential(), L = 9.0, β = 0.5, λ = 6.0596),
    (name = "EwaldCoulombInteraction", U = EwaldCoulombInteraction(1.0; tol = 1.0e-4), dim = 3, V = NoPotential(), L = 6.0, β = 1.0, λ = 0.5),
    (name = "EwaldDipolarInteraction", U = EwaldDipolarInteraction(0.5; rcore = 0.3, tol = 1.0e-4), dim = 3, V = NoPotential(), L = 6.0, β = 1.0, λ = 0.5),
)

# Representative interactions exercised across all (action x ensemble) combinations in every
# section, and representative interactions covering every `check_action` family in Section 1.
const FULL_AXES_INTERACTIONS = Set(("NoInteraction", "HarmonicInteraction"))
const FULL_CONSTRUCTION_INTERACTIONS = Set(
    (
        "NoInteraction", "HarmonicInteraction", "ContactInteraction",
        "PrimitivePairInteraction", "PairPotentialInteraction", "EwaldCoulombInteraction",
    )
)
const BOTH_CACHE_INTERACTIONS = Set(("HarmonicInteraction", "ContactInteraction"))

const M_MATRIX = 6
const N_MATRIX = 3

function build_system(spec, U, action, ensemble; cache_pairs::Bool = true, seed::Int = 17)
    return System(
        spec.V, U;
        N = N_MATRIX, M = M_MATRIX, β = spec.β, L = spec.L, dim = spec.dim, λ = spec.λ,
        action, ensemble, cache_pairs, seed,
    )
end

# Inline try/catch returning :ok, :argerr, or the unexpected exception, avoiding closure-type
# compilation across hundreds of matrix cells.
macro classify(expr)
    return quote
        try
            $(esc(expr))
            :ok
        catch e
            e isa ArgumentError ? :argerr : e
        end
    end
end

function make_canonical_bundle()
    return (Displace(0.5), MultiTryDisplace(0.5; trials = 3), Reshape(3), Permute(3))
end

function make_gc_bundle()
    return (
        Displace(0.5), MultiTryDisplace(0.5; trials = 3), Reshape(3), Permute(3),
        OpenClose(3; sector_weight = 0.8), AdvanceRecede(2), Swap(3),
    )
end

function exercise_observable(s, o)
    observe!(o, s)
    if hasmethod(estimate, Tuple{typeof(o)})
        r = @classify estimate(o)
        r === :ok || r === :argerr || throw(r)
    end
    if hasmethod(distribution, Tuple{typeof(o)})
        r = @classify distribution(o)
        r === :ok || r === :argerr || throw(r)
    end
    return nothing
end

function report_cell(res, kind, aname, ename, sname; extra = "")
    if res !== :ok && res !== :argerr
        @error "Unexpected error in $kind" extra action = aname ensemble = ename interaction = sname exception = res
    end
    @test res === :ok || res === :argerr
    return nothing
end

macro test_obs(oname, make_expr, s, aname, ename, sname)
    return quote
        local res = @classify begin
            local o = $(esc(make_expr))
            exercise_observable($(esc(s)), o)
        end
        report_cell(res, "observable cell", $(esc(aname)), $(esc(ename)), $(esc(sname)); extra = $(esc(oname)))
    end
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
        cp_list = spec.name in BOTH_CACHE_INTERACTIONS ? (true, false) : (true,)
        acts = spec.name in FULL_CONSTRUCTION_INTERACTIONS ? ACTIONS : (ACTIONS[1],)
        for (aname, action) in acts, (ename, ensemble) in ENSEMBLES, cache_pairs in cp_list
            res = @classify begin
                s = build_system(spec, Up, action, ensemble; cache_pairs)
                @assert check_invariants(s) "invariants failed after construction"
            end
            report_cell(res, "System construction", aname, ename, spec.name; extra = cache_pairs)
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
            base_ok = @classify build_system(spec, Up, action, ensemble; seed = 23)
            base_ok === :ok || continue
            test_uncached = (spec.name == "ContactInteraction") ||
                (spec.name == "HarmonicInteraction" && ((aname == "Primitive" && ename == "Canonical") || (aname == "TakahashiImada" && ename == "GrandCanonical")))
            cp_list = test_uncached ? (true, false) : (true,)
            is_gc = ensemble isa GrandCanonical
            for cache_pairs in cp_list
                # Exercise compatible moves together in one thermalise! specialization per bundle;
                # if a bundle throws ArgumentError, fall back to smaller/individual moves so no
                # unexpected error can hide behind another move's boundary rejection.
                bundle_specs = is_gc ?
                    (
                        ("gc_all", make_gc_bundle, 40),
                        ("EventChainDisplace", () -> (EventChainDisplace(0.5), OpenClose(3; sector_weight = 0.8)), 20),
                        ("canonical_no_oc", make_canonical_bundle, 10),
                    ) :
                    (
                        ("all_moves", make_gc_bundle, 40),
                        ("EventChainDisplace", () -> (EventChainDisplace(0.5),), 20),
                    )
                for (bname, mk_bundle, steps) in bundle_specs
                    res = @classify begin
                        s = build_system(spec, Up, action, ensemble; cache_pairs, seed = 23)
                        thermalise!(s, mk_bundle(); steps)
                        @assert check_invariants(s) "invariants failed after $bname"
                    end
                    report_cell(res, "move bundle", aname, ename, spec.name; extra = (bname, cache_pairs))
                    if res === :argerr && bname != "canonical_no_oc" && bname != "EventChainDisplace"
                        for m in collect(Any, mk_bundle())
                            ires = @classify begin
                                s = build_system(spec, Up, action, ensemble; cache_pairs, seed = 23)
                                thermalise!(s, (m,); steps = 10)
                                @assert check_invariants(s) "invariants failed after $(typeof(m))"
                            end
                            report_cell(ires, "move cell", aname, ename, spec.name; extra = (typeof(m), cache_pairs))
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
            base_ok = @classify begin
                s = build_system(spec, Up, action, ensemble; cache_pairs = true, seed = 31)
            end
            base_ok === :ok || continue

            # Reuse the `all_moves` / `gc_all` tuple type already compiled in Section 2.
            moves = make_gc_bundle()
            mtry = @classify thermalise!(s, moves; steps = 10)
            if mtry === :argerr
                moves = make_canonical_bundle()
                thermalise!(s, moves; steps = 10)
            elseif mtry !== :ok
                @error "Unexpected error in pre-observation thermalise!" action = aname ensemble = ename interaction = spec.name exception = mtry
                @test false
                continue
            end

            full_axes = spec.name in FULL_AXES_INTERACTIONS
            if full_axes
                # Exercise measure! across every (action, ensemble) pair on the full-axes systems.
                e_obs = ThermodynamicEnergy(s)
                mres = @classify begin
                    measure!(s, moves, (e_obs,); steps = 10, every = 2)
                    @assert check_invariants(s) "invariants failed after measure!"
                end
                report_cell(mres, "measure!", aname, ename, spec.name)
            end

            # Interaction-dependent observables are tested on every interaction; interaction-
            # independent observables are tested across all (action, ensemble) pairs on the
            # full-axes systems.
            @test_obs "ThermodynamicEnergy" ThermodynamicEnergy(s) s aname ename spec.name
            @test_obs "VirialEnergy" VirialEnergy(s) s aname ename spec.name
            @test_obs "CentroidVirialEnergy" CentroidVirialEnergy(s) s aname ename spec.name
            @test_obs "RegionDensityMatrix" RegionDensityMatrix(s, moves, Cells(4)) s aname ename spec.name
            if full_axes
                @test_obs "Density" Density(s; nbins = 8) s aname ename spec.name
                @test_obs "PairDistance" PairDistance(s; nbins = 8, rmax = 2.0) s aname ename spec.name
                @test_obs "PairCorrelation" PairCorrelation(s; nbins = 8, rmax = 2.0) s aname ename spec.name
                @test_obs "StructureFactor" StructureFactor(s; nmax = 1) s aname ename spec.name
                @test_obs "DensityITCF" DensityITCF(s; nmax = 1) s aname ename spec.name
                @test_obs "PermutationCycles" PermutationCycles(s) s aname ename spec.name
                @test_obs "WindingNumber" WindingNumber(s; wmax = 2) s aname ename spec.name
                @test_obs "WindingSuperfluidFraction" WindingSuperfluidFraction(s) s aname ename spec.name
                @test_obs "RotationalSuperfluidFraction" RotationalSuperfluidFraction(s; rmax = 2.0) s aname ename spec.name
                @test_obs "ParticleNumber" ParticleNumber(s) s aname ename spec.name
                @test_obs "Compressibility" Compressibility(s) s aname ename spec.name
                @test_obs "GreensFunction" GreensFunction(s, moves; nmax = 1) s aname ename spec.name
                @test_obs "OneBodyDensityMatrix" OneBodyDensityMatrix(s, moves; nbins = 8, rmax = 2.0) s aname ename spec.name
                @test_obs "CondensateFraction" CondensateFraction(s, moves) s aname ename spec.name
            end
        end
    end
end
