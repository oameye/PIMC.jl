# PIMC.jl side of the cross-code comparison: one run of a workload, thermalised and then
# measured for a fixed number of steps, printing the energy, its error and the wall time of
# the measurement.
# Usage: julia --project=<PIMC.jl> pimcjl.jl workload key=value ...
using PIMC
using PIMC: AbstractInteraction, pair_potential

# The HFDHE2 potential in the primitive approximation, cut at rc, as the other codes use it:
# -τ/2 (V(r) + V(r′)) on each pair link.
struct PrimitiveAziz <: AbstractInteraction
    rc2::Float64
end
aziz(U::PrimitiveAziz, rr) = rr > U.rc2 ? 0.0 : pair_potential(AzizPotential(), sqrt(rr))
PIMC.pair_action(U::PrimitiveAziz, rr, rr′, dd, τ, λ) = -τ / 2 * (aziz(U, rr) + aziz(U, rr′))
PIMC.pair_action_derivative(U::PrimitiveAziz, rr, rr′, dd, τ, λ) = -(aziz(U, rr) + aziz(U, rr′)) / 2

function parse_args(args)
    kv = Dict{String, String}()
    for a in args
        k, v = split(a, '='; limit = 2)
        kv[k] = v
    end
    return kv
end
getf(kv, k, d) = parse(Float64, get(kv, k, string(d)))
geti(kv, k, d) = round(Int, getf(kv, k, d))

# Bulk ⁴He in a periodic cube: N atoms at density n (Å⁻³), β in K⁻¹, M slices.
function helium(kv)
    N, n, β, M = geti(kv, "N", 16), getf(kv, "n", 0.02198), getf(kv, "beta", 0.5), geti(kv, "M", 50)
    L = (N / n)^(1 / 3)
    rc = getf(kv, "rc", L / 2)
    U = get(kv, "action", "primitive") == "primitive" ? PrimitiveAziz(rc^2) :
        PairPotentialInteraction(AzizPotential(); rmax = rc)
    ensemble = haskey(kv, "mu") ? GrandCanonical(getf(kv, "mu", 0); capacity = geti(kv, "capacity", 2N)) : Canonical()
    return System(NoPotential(), U; N, M, β, L, dim = 3, λ = 6.0596, ensemble, seed = geti(kv, "seed", 1))
end

function main(args)
    workload, kv = args[1], parse_args(args[2:end])
    s = workload == "helium" ? helium(kv) : error("unknown workload $workload")
    moves = get(kv, "moves", "worm") == "worm" ? worm_moves(s) : canonical_moves(s)
    steps, therm = geti(kv, "steps", 1_000_000), geti(kv, "therm", 100_000)
    t0 = time_ns()
    thermalise!(s, moves; steps = therm)
    # Continue the tuning until every move has settled, as the error of measure! asks; the
    # extra steps count as thermalisation.
    while true
        try
            measure!(s, moves, (); steps = 0)
            break
        catch err
            err isa ArgumentError || rethrow()
            get(kv, "trace", "0") == "1" && (println(stderr, round((time_ns() - t0) / 1.0e9; digits = 1), " s: ", err.msg); flush(stderr))
            thermalise!(s, moves; steps = therm)
        end
    end
    # A short throwaway measurement compiles the measuring loop, so that the timed run
    # measures the steady state.
    measure!(s, moves, (ThermodynamicEnergy(s), ParticleNumber(s)); steps = 1_000)
    E, Nobs = ThermodynamicEnergy(s), ParticleNumber(s)
    t1 = time_ns()
    every = haskey(kv, "every") ? geti(kv, "every", 0) : sampling_interval(s)
    if get(kv, "trace", "0") == "1"
        chunk, done = cld(10_000_000, every) * every, 0
        while done < steps
            n = min(chunk, steps - done)
            measure!(s, moves, (E, Nobs); steps = n, every)
            done += n
            (println(stderr, round((time_ns() - t1) / 1.0e9; digits = 1), " s: ", done, " steps, sector ", sector(s), ", <N> ", estimate(Nobs).mean); flush(stderr))
        end
    else
        measure!(s, moves, (E, Nobs); steps, every)
    end
    t2 = time_ns()
    e, n = estimate(E), estimate(Nobs)
    tprod = (t2 - t1) / 1.0e9
    println(
        "RESULT code=pimcjl E=", e.mean, " Eerr=", e.error, " neff=", e.effective_samples,
        " N=", n.mean, " Nerr=", n.error, " therm_s=", (t1 - t0) / 1.0e9, " prod_s=", tprod,
        " steps=", steps, " every=", every, " rate=", steps / tprod,
    )
    return
end

main(ARGS)
