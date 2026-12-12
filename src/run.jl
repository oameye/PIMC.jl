# The Monte Carlo driver: move selection, observable scheduling and the public entry points.
# It depends on moves.jl and observables.jl and nothing depends on it.

@inline function step!(move::AbstractMove, s::System, tune::Bool)
    is_applicable(move, sector(s)) || return nothing
    record!(move.stats, attempt!(move, s))
    tune && tune!(move, s)
    return nothing
end

@inline select_and_step!(::Tuple{}, ::Tuple{}, u::Float64, s::System, tune::Bool) = nothing
@inline function select_and_step!(moves::Tuple, cumulative::Tuple, u::Float64, s::System, tune::Bool)
    if u <= first(cumulative) || length(moves) == 1
        step!(first(moves), s, tune)
    else
        select_and_step!(Base.tail(moves), Base.tail(cumulative), u, s, tune)
    end
    return nothing
end

weight(move::AbstractMove) = move.weight

function cumulative_weights(moves::Tuple)
    isempty(moves) && throw(ArgumentError("need at least one move"))
    # each OpenClose defines the G-sector constant C; two would define two targets
    count(m -> m isa OpenClose, moves) <= 1 || throw(ArgumentError("at most one OpenClose move per tuple"))
    c = accumulate(+, map(weight, moves))
    return map(x -> x / last(c), c)
end

# Whether a move acts in the current sector; otherwise every step of the run would be skipped.
acts(::Tuple{}, ::System) = false
acts(moves::Tuple, s::System) = is_applicable(first(moves), sector(s)) || acts(Base.tail(moves), s)

function check_sector(s::System, moves::Tuple)
    acts(moves, s) || throw(ArgumentError("no move acts in the current sector; an open worm needs a move other than Permute, a closed configuration a move other than AdvanceRecede and Swap"))
    return nothing
end

# The worm moves change the number of beads and the open worldline, whose weights under
# `Chin` are not derived (docs/derivations.md §23).
check_action_moves(s::System, moves::Tuple) = check_action_moves(s.action, moves)
check_action_moves(::AbstractAction, ::Tuple) = nothing
function check_action_moves(::Chin, moves::Tuple)
    any(m -> m isa OpenClose || m isa AdvanceRecede || m isa Swap, moves) &&
        throw(ArgumentError("the worm moves OpenClose, AdvanceRecede and Swap are not defined under the Chin action"))
    return nothing
end

# A grand-canonical system thermalised without OpenClose would keep its initial N, so its
# ensemble would never be reached. `measure!` accepts any moves: a move alone is one
# component of the mixture, which leaves the ensemble invariant.
function check_ensemble(s::System, moves::Tuple)
    fixed_particle_number(s) || any(m -> m isa OpenClose, moves) ||
        throw(ArgumentError("a grand-canonical system is thermalised with OpenClose, which inserts and removes worldlines; without it N would stay at its initial value"))
    return nothing
end

check_all(::Tuple{}, ::System, ::Tuple) = nothing
function check_all(observables::Tuple, s::System, moves::Tuple)
    check_observable(first(observables), s, moves)
    return check_all(Base.tail(observables), s, moves)
end

settle_all!(::Tuple{}) = nothing
function settle_all!(moves::Tuple)
    settle!(first(moves))
    return settle_all!(Base.tail(moves))
end

resume_all!(::Tuple{}) = nothing
function resume_all!(moves::Tuple)
    resume!(first(moves))
    return resume_all!(Base.tail(moves))
end

check_tuned_all(::Tuple{}) = nothing
function check_tuned_all(moves::Tuple)
    check_tuned(first(moves))
    return check_tuned_all(Base.tail(moves))
end

# Each observable takes the sample if it observes the current sector (`observes`).
observe_all!(::Tuple{}, ::System, ::Sector.T) = nothing
function observe_all!(observables::Tuple, s::System, current::Sector.T)
    o = first(observables)
    observes(o, current) && observe!(o, s)
    return observe_all!(Base.tail(observables), s, current)
end

function sweep!(s::System, moves::Tuple, cumulative::Tuple, steps::Int, observables::Tuple, every::Int, tune::Bool)
    for step in 1:steps
        select_and_step!(moves, cumulative, uniform(s.choices), s, tune)
        step % every == 0 && observe_all!(observables, s, sector(s))
    end
    return nothing
end

check_move(::AbstractMove, ::System) = nothing

check_moves_all(::Tuple{}, ::System) = nothing
function check_moves_all(moves::Tuple, s::System)
    check_move(first(moves), s)
    return check_moves_all(Base.tail(moves), s)
end

# The cumulative weights of `moves`, after the checks that `thermalise!` makes before it runs.
function check_thermalise(s::System, moves::Tuple)
    cumulative = cumulative_weights(moves)
    check_moves_all(moves, s)
    check_sector(s, moves)
    check_ensemble(s, moves)
    check_action_moves(s, moves)
    return cumulative
end

# The cumulative weights of `moves`, after the checks that `measure!` makes before it runs.
function check_measure(s::System, moves::Tuple, observables::Tuple)
    cumulative = cumulative_weights(moves)
    check_moves_all(moves, s)
    check_all(observables, s, moves)
    check_action_moves(s, moves)
    check_sector(s, moves)
    check_tuned_all(moves)
    return cumulative
end

"""
    thermalise!(s, moves::Tuple; steps)

Apply `steps` moves, each chosen with probability proportional to its weight (the `weight`
keyword of every move constructor, 1 by default), tuning move sizes as they go, and leave
every move at its tuned size. A further call resumes the tuning where the
previous one stopped, so several calls make the same chain as one call of the same total
length. A [`GrandCanonical`](@ref) system needs [`OpenClose`](@ref) among the moves, which
alone changes N; otherwise this throws an `ArgumentError`. Returns `nothing`.

The second half of the steps also sets the [`sampling_interval`](@ref) of `s`, the default
spacing of the samples of [`measure!`](@ref): it reads the autocorrelation time of the
energy there, sampled every four sweeps in closed configurations, which draws no random
number, so the chain is the same as without it. Fewer than 64 samples leave the interval
as it was.
"""
function thermalise!(s::System, moves::Tuple; steps::Integer)
    steps >= 0 || throw(ArgumentError("steps must be non-negative"))
    cumulative = check_thermalise(s, moves)
    resume_all!(moves)
    probed = Int(steps) ÷ 2
    sweep!(s, moves, cumulative, Int(steps) - probed, (), typemax(Int), true)
    sweep_length = sweep_steps(nparticles(s), s.M)
    probe = ThermodynamicEnergy(empty!(s.probe))
    sweep!(s, moves, cumulative, probed, (probe,), 4sweep_length, true)
    settle_all!(moves)
    set_sampling_interval!(s, probe, probed, sweep_length)
    return nothing
end

# Largest change of βμ in one round: ⟨N⟩ grows as e^{βμ} where it is small, so a factor e² per
# round, and where the measured variance is near zero the Newton step would not be finite.
const MAX_BETA_MU_STEP = 2.0

# The next μ from the round at `μ` that measured ⟨N⟩ = `N` and the slope ∂⟨N⟩/∂μ = β⟨δN²⟩:
# the Newton step, capped, and bisection of the bracket [lo, hi] of the target when the
# step leaves it.
function next_chemical_potential(μ::Float64, N::Float64, slope::Float64, target::Float64, β::Float64, lo::Float64, hi::Float64)
    cap = MAX_BETA_MU_STEP / β
    step = slope > 0 ? clamp((target - N) / slope, -cap, cap) : copysign(cap, target - N)
    next = μ + step
    return (isfinite(lo) && isfinite(hi) && !(lo < next < hi)) ? (lo + hi) / 2 : next
end

"""
    tune_chemical_potential!(s, moves::Tuple; target, steps, every = sampling_interval(s), tolerance = 1.0,
                             max_rounds = 30)

Set the chemical potential of the [`GrandCanonical`](@ref) system `s` so that ⟨N⟩ = `target`,
and return it; [`chemical_potential`](@ref) reads it afterwards. Each round
[`thermalise!`](@ref)s `steps` moves at the current μ, measures [`ParticleNumber`](@ref)
over `steps` moves with one sample per `every` (by default the [`sampling_interval`](@ref) of `s`
when the call starts), and stops when |⟨N⟩ - target| is at most
`tolerance` standard errors of the estimate, whose effective sample size must be at least
200 ([`estimate`](@ref)). Otherwise μ moves by the Newton step (target - ⟨N⟩)/(β⟨δN²⟩),
which is 1/∂⟨N⟩/∂μ of [`Compressibility`](@ref), with |Δβμ| at most 2, and by bisection of
the bracket of the target when the step would leave the bracket the rounds have found.

μ is changed between rounds, never during one, and the samples of a round are discarded
when μ moves, so each round is a chain of fixed μ, which satisfies detailed balance. `moves`
are tuned in every round, as in `thermalise!`, and left tuned; a further `thermalise!` at
the returned μ is the usual start of a measurement, in which μ is frozen as the move sizes
are. The run is reproducible: it draws from the generator of `s` alone. The result is
within a few standard errors of ⟨N⟩ of the target, so a longer `steps` gives a closer μ.
Throws an `ArgumentError` unless `0 < target < capacity`, `steps` holds at least two
samples, `tolerance` is positive and `max_rounds` at least one, and an `ErrorException`
when no round converged; μ then keeps its last value.
"""
function tune_chemical_potential!(
        s::System, moves::Tuple; target::Real, steps::Integer, every::Integer = sampling_interval(s), tolerance::Real = 1.0, max_rounds::Integer = 30
    )
    fixed_particle_number(s) && throw(ArgumentError("a canonical system has no chemical potential to tune"))
    0 < target < capacity(s) || throw(ArgumentError("target must lie in (0, capacity) = (0, $(capacity(s))), got $target"))
    every >= 1 || throw(ArgumentError("every must be positive"))
    steps >= 2every || throw(ArgumentError("steps must hold at least two samples, 2 × every = $(2every)"))
    tolerance > 0 || throw(ArgumentError("tolerance must be positive"))
    max_rounds >= 1 || throw(ArgumentError("max_rounds must be at least one"))
    lo, hi = -Inf, Inf
    for _ in 1:Int(max_rounds)
        μ = chemical_potential(s)
        thermalise!(s, moves; steps)
        n = ParticleNumber(s)
        measure!(s, moves, (n,); steps, every)
        e, p = estimate(n), distribution(n).mean
        N = e.mean
        abs(N - target) <= tolerance * e.error && e.effective_samples >= 200 && return μ
        N < target ? (lo = max(lo, μ)) : (hi = min(hi, μ))
        lo < hi || ((N < target) ? (hi = Inf) : (lo = -Inf))
        slope = s.β * (sum(k^2 * p[k + 1] for k in 0:capacity(s)) - N^2)
        set_chemical_potential!(s, next_chemical_potential(μ, N, slope, Float64(target), s.β, lo, hi))
    end
    error("⟨N⟩ did not reach $target within $max_rounds rounds; μ = $(chemical_potential(s)) is the last value tried")
end

"""
    sampling_interval(s::System) -> Int

Steps between two samples of [`measure!`](@ref) when its `every` is not given. It starts at
one sweep, the steps in which the default moves propose every bead once on average, and
[`thermalise!`](@ref) sets it to the spacing that minimises the error of a mean per unit of
run time: for an observable whose samples decorrelate as e^{-t/τ} over τ steps and cost c
steps each, a run of T steps sampled every k steps has a variance of the mean ∝
(k/T) coth(k/2τ) and a cost ∝ T (1 + c/k), whose product (1 + c/k) k coth(k/2τ) is least at
k ≈ (6cτ²)^{1/3} for c ≪ τ (docs/derivations.md §16). τ is that of the energy measured by
`thermalise!`, and c is one sweep, the cost of an observable that reads the whole
configuration.
"""
sampling_interval(s::System) = state_interval(s.state)

# The interval from the energy that thermalise! sampled over its last `probed` steps: those
# steps over 2 n_eff are its integrated autocorrelation time τ in steps.
function set_sampling_interval!(s::System, probe::ThermodynamicEnergy, probed::Int, sweep_length::Int)
    sample_count(probe) >= 64 || return nothing
    n_eff = estimate(probe).effective_samples
    n_eff > 0 || return nothing
    set_state_interval!(s.state, optimal_interval(Float64(sweep_length), probed / (2n_eff)))
    return nothing
end

# The k ≥ 1 that minimises (1 + c/k) k coth(k/2τ), the variance of a mean times the run time
# for samples every k steps that cost c steps each, of a series with autocorrelation e^{-t/τ}.
# The product falls as 2τ c/k for k ≪ τ and grows as k for k ≫ τ, with a single minimum below
# c + 20τ, which a ternary search over the integers finds.
function optimal_interval(c::Float64, τ::Float64)
    cost(k) = (k + c) * coth(k / (2τ))
    lo, hi = 1, max(3, ceil(Int, c + 20τ))
    while hi - lo > 2
        a, b = lo + (hi - lo) ÷ 3, hi - (hi - lo) ÷ 3
        cost(a) <= cost(b) ? (hi = b) : (lo = a)
    end
    return argmin(cost, lo:hi)
end

"""
    measure!(s, moves::Tuple, observables; steps, every = sampling_interval(s))
    measure!(s, moves::Tuple, observables, rule::Until; steps, every = sampling_interval(s))

Apply `steps` moves with frozen move sizes, each chosen with probability proportional to its
weight, and take one sample of every observable after each `every` moves. By default
`every` is the [`sampling_interval`](@ref) that [`thermalise!`](@ref) chose for `s`. `observables` is a
tuple or a named tuple, so results can be read by name; each must have been built for a
system of the same shape as `s`. Pass `()` to advance the chain without observing.

Observables of closed configurations take their samples in the Z sector only: while a worm
is open ([`sector`](@ref)) their scheduled sample is skipped. The G-sector estimators, those
whose constructor takes the moves, such as [`GreensFunction`](@ref), take every scheduled
sample, in both sectors, and must have been built with `moves`. Moves that do not act in the
current sector ([`Permute`](@ref) in the G sector, [`AdvanceRecede`](@ref) and [`Swap`](@ref)
in the Z sector) leave the configuration unchanged and are not counted as attempts.
[`Displace`](@ref), [`Reshape`](@ref) and [`OpenClose`](@ref) act in both. If no move acts
in the current sector, the run would change nothing, and this throws. It also throws an
`ArgumentError` when the sector weight of a thermalised [`OpenClose`](@ref) has not settled,
because a measurement with that weight could stay in one sector throughout; the message says
how to continue. Returns `nothing`; the results are in `observables`.

With a stopping rule [`Until`](@ref) as fourth argument, `steps` is the most the call
measures, and it stops earlier at the first check where the rule's condition holds.
"""
function measure!(s::System, moves::Tuple, observables::Tuple; steps::Integer, every::Integer = sampling_interval(s))
    steps >= 0 || throw(ArgumentError("steps must be non-negative"))
    every >= 1 || throw(ArgumentError("every must be positive"))
    cumulative = check_measure(s, moves, observables)
    return sweep!(s, moves, cumulative, Int(steps), observables, Int(every), false)
end
measure!(s::System, moves::Tuple, observables::NamedTuple; steps::Integer, every::Integer = sampling_interval(s)) =
    measure!(s, moves, values(observables); steps, every)

"""
    Until(done; chunk, min_steps)

A stopping rule for [`measure!`](@ref): measure in chunks of `chunk` steps and stop at the
first check where the condition `done(observables)` holds. The first check comes once
`min_steps` steps have been measured in the call, then one after every chunk, and one after
the last, shortened chunk when the call reaches its `steps`. `done` is called with the
observables as passed to `measure!` (a tuple or a named tuple), between chunks only, so the
Monte Carlo path within a chunk is that of a plain `measure!`. It must return a `Bool`,
depend on the observables alone and change nothing: whether a run stopped on it is
`done(observables)` afterwards. The `do` block syntax passes it first:

```julia
rule = Until(chunk = 10_000, min_steps = 50_000) do obs
    e = estimate(obs.E)
    e.effective_samples >= 200 && e.error < 0.01 * abs(e.mean)
end
measure!(s, moves, (; E), rule; steps = 10^7)
```

`chunk` must be positive and `min_steps` non-negative, or this throws an `ArgumentError`.
In `measure!`, `chunk` is rounded up to a multiple of `every`, so that the samples are spaced
by `every` steps across chunk boundaries and the chain and its samples are those of one plain
`measure!` call of the same length. The same rule can be passed to any number of calls.

Stopping the first time an estimated error falls below a target selects runs whose error is
underestimated. A condition on the error alone reaches it early on runs too short for their
autocorrelation time, whose error is far too small (see [`estimate`](@ref)); the condition
should also require `effective_samples` of at least 200. With that floor, what is left was
measured on one particle in a harmonic trap stopped at a 10 % energy error, where the stop
falls at 200 to 400 effective samples, over 4000 seeds: the pulls (mean - exact)/error at
the stop have a variance of 1.07 and 67 % of them lie within one error, as for chains of a
fixed length at the median stopping point (1.08 and 66 %), and their mean is shifted by
+0.05 errors from that of the fixed length. Without the floor, checked from the second
sample on, 52 % lie within one error instead of 68 %.
"""
struct Until{F}
    done::F
    chunk::Int
    min_steps::Int
    function Until(done::F; chunk::Integer, min_steps::Integer) where {F}
        chunk >= 1 || throw(ArgumentError("chunk must be positive"))
        min_steps >= 0 || throw(ArgumentError("min_steps must be non-negative"))
        return new{F}(done, Int(chunk), Int(min_steps))
    end
end

function measure!(s::System, moves::Tuple, observables, rule::Until; steps::Integer, every::Integer = sampling_interval(s))
    steps >= 0 || throw(ArgumentError("steps must be non-negative"))
    every >= 1 || throw(ArgumentError("every must be positive"))
    chunk = cld(rule.chunk, every) * every
    measured = 0
    while measured < steps
        n = min(chunk, Int(steps) - measured)
        measure!(s, moves, observables; steps = n, every)
        measured += n
        measured >= rule.min_steps && rule.done(observables) && return nothing
    end
    return nothing
end

"""
    to_sector!(s, moves::Tuple, target::Sector.T; max_steps = 10_000_000)

Apply moves with frozen sizes, as [`measure!`](@ref) does without observing, until `s` is in
the sector `target`, and return `nothing`. Nothing is done when it already is. This is how a run
is brought to an open worm before the head and the tail are read
([`worm_head`](@ref), [`worm_tail`](@ref)), or to a closed configuration before a move that
acts there alone is applied. Throws an `ArgumentError` when `s` is in the other sector and
`moves` holds no [`OpenClose`](@ref), which alone changes the sector, and an
`ErrorException` when `target` is not reached within `max_steps` moves.
"""
function to_sector!(s::System, moves::Tuple, target::Sector.T; max_steps::Integer = 10_000_000)
    max_steps >= 0 || throw(ArgumentError("max_steps must be non-negative"))
    sector(s) == target && return nothing
    cumulative = cumulative_weights(moves)
    check_action_moves(s, moves)
    any(m -> m isa OpenClose, moves) || throw(ArgumentError("only OpenClose changes the sector, and the moves hold none"))
    check_tuned_all(moves)
    for _ in 1:Int(max_steps)
        select_and_step!(moves, cumulative, uniform(s.choices), s, false)
        sector(s) == target && return nothing
    end
    error("the sector $target was not reached within $max_steps moves")
end
