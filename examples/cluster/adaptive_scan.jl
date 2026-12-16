# Adaptive replica allocation over a 5-point temperature scan of two trapped bosons.
#
# Every replica runs a fixed step budget with a fresh `replica_seed` (via `Replicas` with
# `offset`), never stopping an individual chain on its own error (ADR 0029, ADR 0093).
# After a pilot batch at every temperature, `next_allocation` assigns each new batch of
# independent replicas to the temperature with the largest pooled error until every point
# meets the target error or the total replica budget is exhausted.
#
# Usage:
#   julia --project=examples --threads=4 examples/cluster/adaptive_scan.jl

using PathIntegralMonteCarlo

function main(;
        betas = [0.25, 0.5, 1.0, 2.0, 4.0],
        target_error = 0.2,
        batch_size = 2,
        pilot_replicas = 2,
        max_replicas = 120,
        therm_steps = 2_000,
        meas_steps = 40_000,
        every = 10,
        seed = 7,
    )
    npts = length(betas)
    templates = [
        let M = max(8, round(Int, 8 * β))
            s = System(HarmonicTrap(1.0); N = 2, M, β, L = 20.0, seed = seed + k)
            moves = canonical_moves(s)
            obs = (E = ThermodynamicEnergy(s),)
            (s, moves, obs)
        end for (k, β) in enumerate(betas)
    ]

    counts = zeros(Int, npts)
    errors = fill(NaN, npts)

    function run_batch!(k::Int, nrep::Int)
        s, moves, obs = templates[k]
        r = Replicas(s, moves; count = nrep, offset = counts[k])
        thermalise!(r; steps = therm_steps)
        measure!(r, obs; steps = meas_steps, every)
        counts[k] += nrep
        e = estimate(obs.E)
        errors[k] = counts[k] >= 2 ? max(e.error, replica_error(obs.E)) : e.error
        return nothing
    end

    # Pilot batch at every grid point.
    for k in 1:npts
        run_batch!(k, pilot_replicas)
    end

    # Adaptive batches until every point meets target_error or budget is spent.
    while sum(counts) + batch_size <= max_replicas
        k = next_allocation(errors, counts, target_error; min_replicas = pilot_replicas)
        k == 0 && break
        run_batch!(k, batch_size)
    end

    total_adaptive = sum(counts)
    uniform_equivalent = maximum(counts) * npts
    println("Adaptive 5-point temperature scan (target_error = $target_error):")
    for k in 1:npts
        e = estimate(templates[k][3].E)
        println("  β = $(betas[k]): E = $(round(e.mean; digits = 4)) ± $(round(errors[k]; digits = 4))  (replicas = $(counts[k]))")
    end
    println("Total replicas: $total_adaptive (uniform to match worst point: $uniform_equivalent, savings: $(round(100 * (1 - total_adaptive / uniform_equivalent); digits = 1))%)")
    return nothing
end

main()
