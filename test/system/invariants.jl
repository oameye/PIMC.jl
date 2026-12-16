using PathIntegralMonteCarlo, Test
using PathIntegralMonteCarlo: observe!
include(joinpath(@__DIR__, "..", "..", "workloads", "workloads.jl"))

const USED_TYPES = Set{Any}()

@testset "Configuration invariants and observable counts hold for every workload" begin
    @testset "$name" for (name, build) in pairs(WORKLOADS)
        s, moves, measurements = build(; seed = 7)
        P, I, A = typeof(s).parameters
        push!(USED_TYPES, P, I, A)
        foreach(x -> push!(USED_TYPES, typeof(x)), (moves..., measurements...))

        @test PathIntegralMonteCarlo.check_invariants(s)
        # Every observable counts samples, one per `observe!`.
        for o in collect(Any, measurements)
            @test sample_count(o) == 0
            observe!(o, s)
            @test sample_count(o) == 1
            observe!(o, s)
            @test sample_count(o) == 2
        end
        @test PathIntegralMonteCarlo.check_invariants(s)

        thermalise!(s, moves; steps = 200)
        holds = true
        for _ in 1:100
            thermalise!(s, moves; steps = 1)
            holds &= PathIntegralMonteCarlo.check_invariants(s)
        end
        for o in collect(Any, measurements)
            observe!(o, s)
            @test sample_count(o) == 3
        end
        @test holds && PathIntegralMonteCarlo.check_invariants(s)
    end
end

@testset "check_invariants detects corruption without repairing it" begin
    @testset "stale potential cache" begin
        s, _, _ = trap_N1_M10(; seed = 3)
        parent(positions(s))[1, 1, 1] += 0.25
        @test_throws ErrorException PathIntegralMonteCarlo.check_invariants(s)
    end
    # A free contact gas: the cached potential stays exact, so only the bound can be stale.
    β, M, λ = 1.0, 8, 0.5
    U = ContactInteraction(1.0; rmax = 1.0, ngrid = 16)
    contact_gas() = System(NoPotential(), U; N = 4, M, β, L = 10.0, λ, seed = 5)
    @testset "stale worldline bound" begin
        s = contact_gas()
        x = positions(s)[1, 4, 1]
        parent(positions(s))[1, 1, 1] = x > 0 ? x - 2.5 : x + 2.5   # far from the centre bead, inside the box
        @test_throws "worldline bound" PathIntegralMonteCarlo.check_invariants(s)
        @test_throws "worldline bound" PathIntegralMonteCarlo.check_invariants(s)   # still detected: nothing repaired
    end
    @testset "stale pair cache" begin
        # no external potential and an unbounded pair potential: only the pair cache can be stale
        s = System(NoPotential(), HarmonicInteraction(1.0); N = 2, M, β, L = 10.0, λ, seed = 5)
        @test PathIntegralMonteCarlo.check_invariants(s)
        parent(positions(s))[1, 3, 1] += 0.25
        @test_throws "cached pair action" PathIntegralMonteCarlo.check_invariants(s)
    end
    @testset "stale force cache" begin
        # no external potential, so the potential cache stays exact; observing the energy loads
        # every slice into the force cache, and a slice that is stale is not compared
        s = System(NoPotential(), HarmonicInteraction(1.0); N = 2, M, β, L = 10.0, λ, seed = 5, action = TakahashiImada())
        PathIntegralMonteCarlo.observe!(ThermodynamicEnergy(s), s)
        @test PathIntegralMonteCarlo.check_invariants(s)
        parent(positions(s))[1, 3, 1] += 0.25
        @test_throws "cached force" PathIntegralMonteCarlo.check_invariants(s)
    end
    @testset "bead outside the box" begin
        s = contact_gas()
        parent(positions(s))[2, 3, 2] = 7.0
        @test_throws "outside the box" PathIntegralMonteCarlo.check_invariants(s)
    end
end

# The corpus promise of workloads.jl: every exported model type appears in a workload.
@testset "Workloads cover every exported potential, interaction, action, move and measurement" begin
    exported(T) = Set(
        x for x in (getfield(PathIntegralMonteCarlo, n) for n in names(PathIntegralMonteCarlo)) if x isa Type &&
            Base.unwrap_unionall(x) isa DataType && !isabstracttype(x) && Base.unwrap_unionall(x) <: T
    )
    used = USED_TYPES
    # A type is covered when a workload uses a concrete type of it: the type itself, or for a
    # parametric type (or a method signature that fixes some of its parameters) an instance.
    covered(T) = any(U -> U <: T, used)
    @test all(covered, exported(PathIntegralMonteCarlo.AbstractPotential))
    prepared(T) = only(Base.return_types(PathIntegralMonteCarlo.prepare_interaction, (T, Int, Float64, Float64, Float64)))
    @test all(T -> covered(T) || covered(prepared(T)), exported(PathIntegralMonteCarlo.AbstractInteraction))
    @test exported(PathIntegralMonteCarlo.AbstractAction) == Set((Primitive, TakahashiImada, Chin))
    @test all(covered, exported(PathIntegralMonteCarlo.AbstractAction))
    @test all(covered, exported(PathIntegralMonteCarlo.AbstractMove))
    # the package's own observables; a test file may add its own method to the public `observe!`
    measurement_types = Set(m.sig.parameters[2] for m in methods(PathIntegralMonteCarlo.observe!) if m.module === PathIntegralMonteCarlo)
    @test length(measurement_types) >= 5
    @test all(covered, measurement_types)
    # An estimator per particle or per pair takes a different accumulator in each ensemble, so
    # a parametric observable used with one of them must be used with every one: each
    # accumulator path then has its own inference, allocation, trim and golden coverage.
    probe(ensemble) = System(HarmonicTrap(1.0); N = 2, M = 4, β = 1.0, L = 10.0, ensemble)
    accumulators = Set(
        last(typeof(PairDistance(probe(e); rmax = 1.0)).parameters) for e in (Canonical(), GrandCanonical(0.0; capacity = 2))
    )
    @test length(accumulators) == 2
    variant(U, A) = U.name.wrapper{(p in accumulators ? A : p for p in U.parameters)...}
    typevars(T) = T isa UnionAll ? (T.var, typevars(T.body)...) : ()
    takes_both(U) = U isa DataType && any(
        ((p, tv),) -> p in accumulators && all(A -> A <: tv.ub, accumulators),
        zip(U.parameters, typevars(U.name.wrapper)),
    )
    per_particle = filter(takes_both, used)
    @test !isempty(per_particle)
    @test all(U -> all(A -> variant(U, A) in used, accumulators), per_particle)
end
