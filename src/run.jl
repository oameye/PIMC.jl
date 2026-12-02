# The Monte Carlo driver: move selection, measurement scheduling and the public entry points.
# It depends on moves.jl and measurements.jl and nothing depends on it.

@inline function step!(move::MonteCarloMove, s::System, tune::Bool)
    applicable(move, s) || return nothing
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

function cumulative_weights(moves::Tuple, weights::Tuple)
    isempty(moves) && throw(ArgumentError("need at least one move"))
    # each OpenClose defines the G-sector constant C; two would define two targets
    count(m -> m isa OpenClose, moves) <= 1 || throw(ArgumentError("at most one OpenClose move per tuple"))
    length(weights) == length(moves) || throw(ArgumentError("need one weight per move"))
    all(w -> w >= 0, weights) && sum(weights) > 0 || throw(ArgumentError("weights must be non-negative and not all zero"))
    c = accumulate(+, map(Float64, weights))
    return map(x -> x / last(c), c)
end

# Whether the selectable moves can close the open worm: an OpenClose whose largest gap covers
# the current one, or one together with AdvanceRecede, which can shrink the gap.
can_close(::Tuple{}, ::Tuple{}, ::System) = (false, false)
function can_close(moves::Tuple, weights::Tuple, s::System)
    closes, shrinks = can_close(Base.tail(moves), Base.tail(weights), s)
    m, w = first(moves), first(weights)
    w > 0 || return closes, shrinks
    m isa OpenClose && return true, shrinks || s.worm.gap <= clamp(move_size(m), 1, s.M - 1)
    m isa AdvanceRecede && return closes, true
    return closes, shrinks
end

function check_sector(s::System, moves::Tuple, weights::Tuple)
    worm_open(s) || return nothing
    closes, shrinks = can_close(moves, weights, s)
    closes && shrinks || throw(ArgumentError("the system has an open worm that these moves cannot close: include OpenClose, and AdvanceRecede if its gap exceeds the largest OpenClose gap"))
    return nothing
end

check_all(::Tuple{}, ::System) = nothing
function check_all(measurements::Tuple, s::System)
    check_measurement(first(measurements), s)
    return check_all(Base.tail(measurements), s)
end

measure_all!(::Tuple{}, ::System) = nothing
function measure_all!(measurements::Tuple, s::System)
    measure!(first(measurements), s)
    return measure_all!(Base.tail(measurements), s)
end

function sweep!(s::System, moves::Tuple, cumulative::Tuple, nsteps::Int, measurements::Tuple, every::Int, tune::Bool)
    for step in 1:nsteps
        select_and_step!(moves, cumulative, rand(s.rng), s, tune)
        step % every == 0 && !worm_open(s) && measure_all!(measurements, s)
    end
    return s
end

"""
    thermalise!(s, moves::Tuple, nsteps; weights = ones)

Apply `nsteps` moves, each chosen with probability proportional to its weight, tuning move
sizes as they go. Take no measurements.
"""
function thermalise!(s::System, moves::Tuple, nsteps::Integer; weights::Tuple = map(_ -> 1.0, moves))
    nsteps >= 0 || throw(ArgumentError("nsteps must be non-negative"))
    cumulative = cumulative_weights(moves, weights)
    check_sector(s, moves, weights)
    return sweep!(s, moves, cumulative, Int(nsteps), (), typemax(Int), true)
end

"""
    run!(s, moves::Tuple, nsteps, measurements::Tuple; every = 10, weights = ones)

Apply `nsteps` moves with frozen move sizes and call every measurement after each `every`
moves. Each measurement must have been built for a system of the same shape as `s`.
Measurements are taken in the Z sector only: while a worm is open ([`sector`](@ref)) the
scheduled measurement is skipped, and moves that do not act in the current sector (the
canonical moves in the G sector, the worm moves other than [`OpenClose`](@ref) in the Z
sector) leave the configuration unchanged and are not counted as attempts. A system left
with an open worm needs moves that can close it: `OpenClose` with a positive weight, and
`AdvanceRecede` when the gap exceeds the largest `OpenClose` gap; otherwise this throws.
"""
function run!(
        s::System, moves::Tuple, nsteps::Integer, measurements::Tuple;
        every::Integer = 10, weights::Tuple = map(_ -> 1.0, moves),
    )
    nsteps >= 0 || throw(ArgumentError("nsteps must be non-negative"))
    every >= 1 || throw(ArgumentError("every must be positive"))
    check_all(measurements, s)
    cumulative = cumulative_weights(moves, weights)
    check_sector(s, moves, weights)
    return sweep!(s, moves, cumulative, Int(nsteps), measurements, Int(every), false)
end
