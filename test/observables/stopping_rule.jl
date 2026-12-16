# The stopping rule `Until` of `measure!`: what it runs and when it checks, and whether the error
# it stops on can be trusted. Stopping the first time the estimated error falls below a
# target selects runs whose error happens to be small; the pulls (mean - exact)/error at the
# stop, over many seeds of a system with an exact finite-M energy, measure what is left of
# that bias when the condition requires 200 effective samples, and show it without that guard.
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))

trap(seed) = System(HarmonicTrap(1.0); N = 1, M = 10, β = 1.0, L = 200.0, dim = 2, λ = 0.5, seed, initial_extent = 2.0)

function thermalised_trap(seed)
    s = trap(seed)
    moves = canonical_moves(s)
    thermalise!(s, moves; steps = 2_000)
    return s, moves
end

@testset "Chunks make the chain of one measurement of the same length" begin
    s, moves = thermalised_trap(1)
    E = ThermodynamicEnergy(s)
    checks = Ref(0)
    rule = Until(chunk = 100, min_steps = 300) do observables
        checks[] += 1
        @test observables.E === E          # the observables as passed, named
        false
    end
    @test measure!(s, moves, (; E), rule; steps = 1_050) === nothing
    @test checks[] == 9             # after 300, 400, ..., 1000 steps and at the cap

    reference, reference_moves = thermalised_trap(1)
    E_reference = ThermodynamicEnergy(reference)
    measure!(reference, reference_moves, (E_reference,); steps = 1_050)
    @test positions(s) == positions(reference)
    @test estimate(E) == estimate(E_reference)
end

@testset "The run stops at the first check where the condition holds" begin
    s, moves = thermalised_trap(2)
    E = ThermodynamicEnergy(s)
    checks = Ref(0)
    measure!(s, moves, (E,), Until(_ -> (checks[] += 1) == 3; chunk = 200, min_steps = 0); steps = 10_000, every = 20)

    reference, reference_moves = thermalised_trap(2)
    E_reference = ThermodynamicEnergy(reference)
    measure!(reference, reference_moves, (E_reference,); steps = 600, every = 20)
    @test checks[] == 3
    @test positions(s) == positions(reference)
    @test estimate(E) == estimate(E_reference)
end

@testset "A chunk is rounded up to a multiple of every" begin
    s, moves = thermalised_trap(5)
    checks = Ref(0)
    measure!(s, moves, (), Until(_ -> (checks[] += 1; false); chunk = 15, min_steps = 0); steps = 100, every = 10)
    @test checks[] == 5             # after 20, 40, 60, 80 and 100 steps
end

@testset "A cap of zero steps measures nothing and checks nothing" begin
    s, moves = thermalised_trap(3)
    before = copy(positions(s))
    checks = Ref(0)
    measure!(s, moves, (), Until(_ -> (checks[] += 1; true); chunk = 10, min_steps = 0); steps = 0)
    @test checks[] == 0
    @test positions(s) == before
end

@testset "Invalid keywords throw before any step" begin
    s, moves = thermalised_trap(4)
    before = copy(positions(s))
    always(_) = true
    @test_throws ArgumentError Until(always; chunk = 0, min_steps = 0)
    @test_throws ArgumentError Until(always; chunk = 10, min_steps = -1)
    @test_throws ArgumentError measure!(s, moves, (), Until(always; chunk = 10, min_steps = 0); steps = 100, every = 0)
    @test_throws ArgumentError measure!(s, moves, (), Until(always; chunk = 10, min_steps = 0); steps = -1)
    @test positions(s) == before
end

# The energy of one particle in the trap measured until its error is below 10 % of the mean,
# so that the stop falls at a few hundred effective samples where the selection is strongest
# for an error that is otherwise calibrated. Returns the pulls at the stop and the effective
# sample sizes.
function stopped(seeds; floor, chunk, min_steps)
    exact = exact_energy_1(1.0, 10, 2)
    pull, effective = Float64[], Float64[]
    for seed in seeds
        s, moves = thermalised_trap(seed)
        E = ThermodynamicEnergy(s)
        target(observables) = (e = estimate(only(observables)); e.effective_samples >= floor && e.error < 0.1 * abs(e.mean))
        measure!(s, moves, (E,), Until(target; chunk, min_steps); steps = 1_000_000, every = 10)
        target((E,)) || error("seed $seed did not reach the target")
        e = estimate(E)
        push!(pull, (e.mean - exact) / e.error)
        push!(effective, e.effective_samples)
    end
    return pull, effective
end

"""Pulls of the same chains measured for a fixed number of steps: the control without a stopping rule."""
function fixed_length(seeds; steps)
    exact = exact_energy_1(1.0, 10, 2)
    return map(seeds) do seed
        s, moves = thermalised_trap(seed)
        E = ThermodynamicEnergy(s)
        measure!(s, moves, (E,); steps, every = 10)
        e = estimate(E)
        (e.mean - exact) / e.error
    end
end

coverage(p) = count(x -> abs(x) < 1, p) / length(p)

# The stop is tested against a control: the same 4000 chains measured for 3000 steps, near
# the median stopping point of 3300, so that what the comparison sees is the stopping rule and
# not the calibration of the blocked error itself. Measured: the stop leaves the pull variance
# at 1.15 (1.18 in the control) and moves the mean pull from -0.03 to +0.02. The control lies
# above one because at 3000 steps, about 200 effective samples, the blocked error misses part
# of the slow centre-of-mass mode that Displace carries (ADR 0048 (ii)); at 3·10⁴ steps its
# pull variance is 0.98. With a floor of 100 effective samples instead of 200 the variance is
# 1.40 and the mean pull 0.15.
#
# Bounds: a pull variance over 4000 seeds has a relative standard error of √(2/4000) = 0.022,
# the ratio of two of them 0.032 at most, so 1.1 is three of those; the difference of the two
# mean pulls has a standard error of 0.023 at most, and 0.1 is what remains of a tenth of an
# error after the measured 0.05. The absolute checks stay as a coarse guard.
@testset "The error at the stop is not biased low when 200 effective samples are required" begin
    p, effective = stopped(1:4000; floor = 200, chunk = 100, min_steps = 1_000)
    control = fixed_length(1:4000; steps = 3_000)
    @info "stopped at 10 %, at least 200 effective samples" variance = pull_variance(p) mean = pull_mean(p) coverage = coverage(p) effective_samples = extrema(effective) control_variance = pull_variance(control) control_mean = pull_mean(control)
    @test all(>=(200), effective)
    @test pull_variance(p) < 1.1 * pull_variance(control)
    @test abs(pull_mean(p) - pull_mean(control)) < 0.1
    @test calibrated(p)
    @test coverage(p) > 0.59
end

# Without the floor, and checked from the second sample on, the condition is met by runs
# whose error is far too small: some report no error at all.
@testset "Without the guards the error at the stop is biased low" begin
    p, effective = stopped(1:1000; floor = 0, chunk = 20, min_steps = 20)
    @info "stopped at 10 %, no floor" coverage = coverage(p) effective_samples = extrema(effective)
    @test !calibrated(p)
    @test coverage(p) < 0.59
end
