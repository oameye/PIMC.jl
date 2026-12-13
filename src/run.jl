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
    return cumulative
end

# The cumulative weights of `moves`, after the checks that `measure!` makes before it runs.
function check_measure(s::System, moves::Tuple, observables::Tuple)
    cumulative = cumulative_weights(moves)
    check_moves_all(moves, s)
    check_all(observables, s, moves)
    check_sector(s, moves)
    check_tuned_all(moves)
    return cumulative
end

"""
    thermalise!(s, moves::Tuple; steps)

Apply `steps` moves, each chosen with probability proportional to its weight (the `weight`
keyword of every move constructor, 1 by default), tuning move sizes as they go, and leave
every move at its tuned size. Observe nothing. A further call resumes the tuning where the
previous one stopped, so several calls make the same chain as one call of the same total
length. A [`GrandCanonical`](@ref) system needs [`OpenClose`](@ref) among the moves, which
alone changes N; otherwise this throws an `ArgumentError`. Returns `nothing`.
"""
function thermalise!(s::System, moves::Tuple; steps::Integer)
    steps >= 0 || throw(ArgumentError("steps must be non-negative"))
    cumulative = check_thermalise(s, moves)
    resume_all!(moves)
    sweep!(s, moves, cumulative, Int(steps), (), typemax(Int), true)
    settle_all!(moves)
    return nothing
end

"""
    measure!(s, moves::Tuple, observables; steps, every = 10)
    measure!(s, moves::Tuple, observables, rule::Until; steps, every = 10)

Apply `steps` moves with frozen move sizes, each chosen with probability proportional to its
weight, and take one sample of every observable after each `every` moves. `observables` is a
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
function measure!(s::System, moves::Tuple, observables::Tuple; steps::Integer, every::Integer = 10)
    steps >= 0 || throw(ArgumentError("steps must be non-negative"))
    every >= 1 || throw(ArgumentError("every must be positive"))
    cumulative = check_measure(s, moves, observables)
    return sweep!(s, moves, cumulative, Int(steps), observables, Int(every), false)
end
measure!(s::System, moves::Tuple, observables::NamedTuple; steps::Integer, every::Integer = 10) =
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
In `measure!`, `chunk` must also be a multiple of `every`, so that the samples are spaced by
`every` steps across chunk boundaries and the chain and its samples are those of one plain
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

function measure!(s::System, moves::Tuple, observables, rule::Until; steps::Integer, every::Integer = 10)
    steps >= 0 || throw(ArgumentError("steps must be non-negative"))
    every >= 1 || throw(ArgumentError("every must be positive"))
    rule.chunk % every == 0 || throw(ArgumentError("the chunk of the rule must be a multiple of every, so that samples stay evenly spaced"))
    measured = 0
    while measured < steps
        n = min(rule.chunk, Int(steps) - measured)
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
    any(m -> m isa OpenClose, moves) || throw(ArgumentError("only OpenClose changes the sector, and the moves hold none"))
    check_tuned_all(moves)
    for _ in 1:Int(max_steps)
        select_and_step!(moves, cumulative, uniform(s.choices), s, false)
        sector(s) == target && return nothing
    end
    error("the sector $target was not reached within $max_steps moves")
end
