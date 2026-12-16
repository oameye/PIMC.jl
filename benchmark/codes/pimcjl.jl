# PathIntegralMonteCarlo.jl side of the cross-code comparison (#14): runs a shared workload (`trap`,
# `free_box`, or `helium`), thermalises until settled, measures for a fixed number of
# steps, and prints the energy, particle number, superfluid fraction, exchange-cycle
# distribution, and wall time.
#
# Usage: julia --project=<PathIntegralMonteCarlo.jl> benchmark/codes/pimcjl.jl <workload> [key=value ...]
using PathIntegralMonteCarlo
using PathIntegralMonteCarlo: AbstractInteraction, pair_potential

# Primitive HFDHE2 pair interaction with an arbitrary cutoff `rc` (including `rc > L/2` to
# reproduce the full minimum-image cube sum used by DelMaestroGroup/pimc's estimator).
struct PrimitiveAziz <: AbstractInteraction
    rc2::Float64
end
aziz(U::PrimitiveAziz, rr) = rr > U.rc2 ? 0.0 : pair_potential(AzizPotential(), sqrt(rr))
PathIntegralMonteCarlo.pair_action(U::PrimitiveAziz, rr, rr′, dd, τ, λ) = -τ / 2 * (aziz(U, rr) + aziz(U, rr′))
PathIntegralMonteCarlo.pair_action_derivative(U::PrimitiveAziz, rr, rr′, dd, τ, λ) = -(aziz(U, rr) + aziz(U, rr′)) / 2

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

# 2D interacting bosons in a harmonic trap (matches worm-pimc `validate_pbc.sh`).
function trap(kv)
    β, M = getf(kv, "beta", 1.0), geti(kv, "M", 24)
    ω, κ = getf(kv, "omega", 1.0), getf(kv, "kappa", 0.3)
    L, dim, λ = getf(kv, "L", 16.0), geti(kv, "dim", 2), getf(kv, "lambda", 0.5)
    N = geti(kv, "N", 2)
    U = κ == 0 ? NoInteraction() : HarmonicInteraction(κ)
    ensemble = haskey(kv, "mu") ? GrandCanonical(getf(kv, "mu", -0.3); capacity = geti(kv, "capacity", 30)) : Canonical()
    return System(HarmonicTrap(ω), U; N, M, β, L, dim, λ, ensemble, seed = geti(kv, "seed", 11))
end

# Ideal bosons in a periodic box (matches worm-pimc `validate_pbc.sh`).
function free_box(kv)
    β, M = getf(kv, "beta", 2.0), geti(kv, "M", 24)
    L, dim, λ = getf(kv, "L", 3.0), geti(kv, "dim", 3), getf(kv, "lambda", 0.5)
    N = geti(kv, "N", 4)
    ensemble = haskey(kv, "mu") ? GrandCanonical(getf(kv, "mu", -0.1); capacity = geti(kv, "capacity", 60)) : Canonical()
    return System(NoPotential(); N, M, β, L, dim, λ, ensemble, seed = geti(kv, "seed", 11))
end

# Bulk ⁴He in a periodic cube: N atoms at density n (Å⁻³), β in K⁻¹, M slices.
function helium(kv)
    N, n, β, M = geti(kv, "N", 16), getf(kv, "n", 0.02198), getf(kv, "beta", 0.5), geti(kv, "M", 50)
    L = (N / n)^(1 / 3)
    rc = getf(kv, "rc", L / 2)
    action_name = get(kv, "action", "primitive")
    U = if action_name == "primitive"
        rc <= L / 2 ? PrimitivePairInteraction(AzizPotential(); rmax = rc) : PrimitiveAziz(rc^2)
    elseif action_name == "primitive_custom"
        PrimitiveAziz(rc^2)
    else
        PairPotentialInteraction(AzizPotential(); rmax = rc)
    end
    ensemble = haskey(kv, "mu") ? GrandCanonical(getf(kv, "mu", 0); capacity = geti(kv, "capacity", 2N)) : Canonical()
    return System(NoPotential(), U; N, M, β, L, dim = 3, λ = 6.0596, ensemble, seed = geti(kv, "seed", 1))
end

function main(args)
    workload, kv = args[1], parse_args(args[2:end])
    s = if workload == "helium"
        helium(kv)
    elseif workload == "trap"
        trap(kv)
    elseif workload == "free_box"
        free_box(kv)
    else
        error("unknown workload $workload (expected helium, trap, or free_box)")
    end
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
    measure!(s, moves, (ThermodynamicEnergy(s), ParticleNumber(s), PermutationCycles(s)); steps = 1_000)
    E = ThermodynamicEnergy(s)
    Nobs = ParticleNumber(s)
    Cyc = PermutationCycles(s)
    obs = workload == "free_box" ? (E, Nobs, Cyc, WindingSuperfluidFraction(s)) : (E, Nobs, Cyc)
    t1 = time_ns()
    every = haskey(kv, "every") ? geti(kv, "every", 0) : sampling_interval(s)
    if get(kv, "trace", "0") == "1"
        chunk, done = cld(10_000_000, every) * every, 0
        while done < steps
            n = min(chunk, steps - done)
            measure!(s, moves, obs; steps = n, every)
            done += n
            (println(stderr, round((time_ns() - t1) / 1.0e9; digits = 1), " s: ", done, " steps, sector ", sector(s), ", <N> ", estimate(Nobs).mean); flush(stderr))
        end
    else
        measure!(s, moves, obs; steps, every)
    end
    t2 = time_ns()
    e, n, c = estimate(E), estimate(Nobs), estimate(Cyc)
    tprod = (t2 - t1) / 1.0e9
    extra = workload == "free_box" ? string(" rhos=", estimate(obs[4]).mean, " rhoserr=", estimate(obs[4]).error) : ""
    println(
        "RESULT code=pimcjl workload=", workload, " E=", e.mean, " Eerr=", e.error, " neff=", e.effective_samples,
        " N=", n.mean, " Nerr=", n.error, " exch=", c.mean, " excherr=", c.error, extra,
        " therm_s=", (t1 - t0) / 1.0e9, " prod_s=", tprod,
        " steps=", steps, " every=", every, " rate=", steps / tprod,
    )
    cdist = distribution(Cyc)
    println("CYCLES ", join(round.(cdist.mean[1:min(6, end)]; digits = 5), ' '))
    return
end

main(ARGS)
