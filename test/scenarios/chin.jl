# The Chin action against exact results at a fixed number of beads (docs/derivations.md §23).
# In the harmonic trap the potential term of every slice is harmonic with a frequency of its
# own on the odd and the even slices, so the ring is a Gaussian with a two-site cell and the
# energy, the exchange probability and the free energy have closed forms. The kernel of one
# step is compared with the exact one on a grid, which shows the order of the action for the
# density matrix and not for the trace alone.
using PIMC, Test
using LinearAlgebra: Diagonal
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "run.jl"))

function dominated_run(s, moves, observables; steps = 600_000)
    thermalise!(s, moves; steps = 20_000)
    measure!(s, moves, observables; steps, every = 10)
    return observables
end

@testset "The exact energy converges as τ⁴ for every α" for α in (0.0, 0.3, 1.0)
    β, exact = 4.0, coth(2.0) / 2
    chin(M) = abs(chin_mode_energy(chin_cell_angles(M, true), β / M, 1.0, M, α) - exact)
    @test log2(chin(64) / chin(128)) ≈ 4 atol = 0.02
    primitive(M) = abs(mode_energy(periodic(M), β / M, 1.0, M) - exact)
    @test chin(16) < primitive(16) / 5
end

# One step of the factorisation on a grid, applied to a smooth function and compared with the
# exact oscillator e^{-εH}, ε = 2τ, whose kernel is that of Mehler. The symmetric form of the
# pair of slices is e^{-τU₁/2} K e^{-τU₂} K e^{-τU₁/2} with the free kernel K of a time step τ.
# The error of an operator is its action on a state that is not an eigenstate of H: it is of
# order ε⁵ for the Chin step, fourth order per unit time, and of order ε³ for the Takahashi-Imada
# step e^{-εW/2} K(ε) e^{-εW/2}, which is fourth order for the trace only. The action on a state
# is what an off-diagonal estimator reads.
@testset "One step is fourth order as an operator" begin
    xs = range(-9, 9; length = 721)
    h = step(xs)
    free(t) = [exp(-(x - y)^2 / (2t)) / sqrt(2π * t) * h for x in xs, y in xs]
    mehler(ε) = [exp(-((x^2 + y^2) * cosh(ε) - 2x * y) / (2sinh(ε))) / sqrt(2π * sinh(ε)) * h for x in xs, y in xs]
    ψ = [(1 + 0.3x) * exp(-(x - 0.6)^2 / 2) for x in xs]
    errors(kernel, τs) = [maximum(abs, kernel(τ) * ψ - mehler(2τ) * ψ) for τ in τs]
    chin(α) = τ -> begin
        (c₁, d₁), (c₂, d₂) = PIMC.slice_weights(Chin(; α), 1), PIMC.slice_weights(Chin(; α), 2)
        U(c, d) = [exp(-τ * (c * x^2 / 2 + d * τ^2 * x^2 / 2)) for x in xs]
        D₁, D₂ = Diagonal(sqrt.(U(c₁, d₁))), Diagonal(U(c₂, d₂))
        K = free(τ)
        D₁ * K * D₂ * K * D₁
    end
    ti(τ) = begin
        ε = 2τ
        D = Diagonal([exp(-ε * (x^2 / 2 + ε^2 / 24 * x^2) / 2) for x in xs])
        D * free(ε) * D
    end
    τs = (0.1, 0.05, 0.025)
    order(e) = log2(e[1] / e[2]), log2(e[2] / e[3])
    for α in (0.0, 0.5, 1.0)
        o = order(errors(chin(α), τs))
        @info "Chin step, α = $α" o
        @test all(>(4.5), o)
    end
    o = order(errors(ti, τs))
    @info "Takahashi-Imada step" o
    @test all(<(3.4), o)
end

# β = 4, M = 4 (τ = 1): the exact energies of α = 0, 0.5 and 1 are 1.0236, 1.0488 and 1.0634 in
# two dimensions (the primitive action gives 0.9333 and the continuum 1.0373), at least 7 errors
# of the thermodynamic estimator apart, so every estimate also excludes the other two values of α.
@testset "Harmonic trap, one particle, α = $α" for (α, seed) in ((0.0, 61), (0.5, 62), (1.0, 63))
    β, M = 4.0, 4
    s = System(HarmonicTrap(1.0); N = 1, M, β, L = 200.0, dim = 2, action = Chin(; α), seed, initial_extent = 2.0)
    E, Ev = sample!(s, canonical_moves(s), (ThermodynamicEnergy(s), VirialEnergy(s)); steps = 1_000_000)
    exact = chin_energy_1(β, M, 2, α)
    @info "Chin, α = $α" exact thermodynamic = estimate(E) virial = estimate(Ev) primitive = exact_energy_1(β, M, 2)
    @test agrees(estimate(E), exact)
    @test agrees(estimate(Ev), exact)
    @test !agrees(estimate(E), exact_energy_1(β, M, 2))
    for other in (0.0, 0.5, 1.0)
        other == α || @test !agrees(estimate(E), chin_energy_1(β, M, 2, other))
    end
end

β, M = 3.0, 6
# Each move with most of the weight: the potential term of the acceptance depends on the parity
# of the slice, so a wrong parity in one of them shifts the energy.
@testset "Stationarity, $name" for (name, N, moves, seed) in (
        ("Displace", 1, () -> (Displace(1.0; weight = 9), Reshape(5)), 64),
        ("Reshape", 1, () -> (Reshape(5),), 65),
        ("Permute", 2, () -> (Permute(5; weight = 4), Reshape(5)), 66),
    )
    α = 0.3
    s = System(HarmonicTrap(1.0); N, M, β, L = 200.0, dim = 2, action = Chin(; α), seed, initial_extent = 2.0)
    E, Ev, C = dominated_run(s, moves(), (ThermodynamicEnergy(s), VirialEnergy(s), PermutationCycles(s)))
    exact = N == 1 ? chin_energy_1(β, M, 2, α) : chin_energy_2bosons(β, M, 2, α)
    @test agrees(estimate(E), exact)
    @test agrees(estimate(Ev), exact)
    N == 2 && @test agrees(estimate(C), chin_exchange_probability(β, M, 2, α))
end

@testset "What the Chin action refuses" begin
    trap(; action, M = 8, kwargs...) = System(HarmonicTrap(1.0); N = 2, M, β = 2.0, L = 12.0, seed = 1, action, kwargs...)
    @test trap(action = Chin()) isa System{HarmonicTrap, NoInteraction, Chin}
    @test_throws "α must lie" Chin(α = 1.5)
    @test_throws "α must lie" Chin(α = -0.1)
    @test_throws "even bead count" trap(action = Chin(), M = 6 + 1)
    @test_throws "exact two-body propagator" System(HarmonicTrap(1.0), HarmonicInteraction(1.0); N = 2, M = 8, β = 2.0, L = 12.0, action = Chin())
    @test_throws "Canonical ensemble only" trap(action = Chin(), ensemble = GrandCanonical(1.0; capacity = 4))
    s = trap(action = Chin())
    worm = (OpenClose(4), Reshape(3))
    @test_throws "worm moves" measure!(s, worm, (); steps = 10)
    @test_throws "worm moves" thermalise!(s, worm; steps = 10)
    @test_throws "worm moves" to_sector!(s, worm, Sector.G)
    @test_throws "not defined under the Chin action" Density(s)
    @test_throws "not defined under the Chin action" PairDistance(s)
    @test_throws "not defined under the Chin action" RotationalSuperfluidFraction(s)
    # the global winding fraction reads links only; the local profile bins beads
    w = System(NoPotential(); N = 2, M = 8, β = 2.0, L = 4.0, seed = 1, action = Chin())
    @test_throws "not defined under the Chin action" WindingSuperfluidFraction(w, Cells(4))
    f = WindingSuperfluidFraction(w)
    measure!(w, canonical_moves(w), (f,); steps = 200)
    @test sample_count(f) > 0
end
