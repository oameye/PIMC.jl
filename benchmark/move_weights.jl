# The measurement behind the default move weights (docs/derivations.md §2): the gain in
# statistical efficiency, (energy error)² × CPU time at equal weights divided by the same at
# weight k for every window move, as a function of the bead count M at a fixed system.
# Each entry is the geometric mean over seeds, with the spread of its logarithm as the error.
# Usage: julia --project=benchmark benchmark/move_weights.jl [seconds per run] [seeds] [canonical|worm|all]
using PIMC, Printf

const BUDGET = length(ARGS) >= 1 ? parse(Float64, ARGS[1]) : 2.0
const SEEDS = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 6
const SETS = length(ARGS) >= 3 ? ARGS[3] : "all"
SETS in ("canonical", "worm", "all") || error("the move set is canonical, worm or all, got $SETS")
const WEIGHTS = (1, 2, 4, 8, 16, 32, 64)

systems = (
    ("trap, N = 1, β = 1", (M, seed) -> System(HarmonicTrap(1.0); N = 1, M, β = 1.0, L = 16.0, seed), (10, 40)),
    ("trap, harmonic pair, N = 2, β = 1", (M, seed) -> System(HarmonicTrap(1.0), HarmonicInteraction(2.0); N = 2, M, β = 1.0, L = 16.0, seed), (10, 40)),
    ("free, N = 4, β = 1, L = 4", (M, seed) -> System(NoPotential(); N = 4, M, β = 1.0, L = 4.0, seed), (16,)),
    ("trap, harmonic pair, N = 4, β = 4", (M, seed) -> System(HarmonicTrap(1.0), HarmonicInteraction(0.5); N = 4, M, β = 4.0, L = 40.0, seed), (8, 16, 32, 64, 128)),
    ("trap, contact, N = 8, β = 2", (M, seed) -> System(HarmonicTrap(1.0), ContactInteraction(1.0; rmax = 3.0, ngrid = 32); N = 8, M, β = 2.0, L = 32.0, seed, initial_extent = 3.0), (10, 20, 40)),
    ("square lattice, N = 16, β = 4", (M, seed) -> System(OpticalLattice(4.0, lattice_angles(1); scale = 0.5); N = 16, M, β = 4.0, L = 8.0, seed), (25, 50, 100)),
)

# (error² × time, exchange error² × time) of one run with the given move tuple
function cost(s, moves)
    thermalise!(s, moves; steps = 100_000)
    E, C = ThermodynamicEnergy(s), PermutationCycles(s)
    t = @elapsed measure!(s, moves, (E, C); steps = 20_000)
    steps = max(20_000, round(Int, BUDGET / t * 20_000))
    t = @elapsed measure!(s, moves, (E, C); steps)
    return estimate(E).error^2 * t, estimate(C).error^2 * t
end

function canonical(s, k)
    d, r, p = canonical_moves(s)
    return (Displace(move_size(d)), Reshape(move_size(r); weight = k), Permute(move_size(p); weight = k))
end

function worm(s, k)
    d, r, o, a, w = worm_moves(s)
    return (
        Displace(move_size(d)), Reshape(move_size(r); weight = k), OpenClose(move_size(o); weight = k),
        AdvanceRecede(move_size(a); weight = k), Swap(move_size(w); weight = k),
    )
end

geomean(x) = exp(sum(log, x) / length(x))
spread(x) = (l = log.(x); m = sum(l) / length(l); sqrt(sum(abs2, l .- m) / (length(l) - 1) / length(l)))

function scan(name, build, Ms, moves, which, label)
    println("\n", name, ", ", label, " (gain over equal weights; ± is the relative error)")
    @printf("%6s", "M")
    foreach(k -> @printf("%14s", "k = $k"), WEIGHTS[2:end])
    println()
    for M in Ms
        base = [cost(build(M, seed), moves(build(M, seed), 1))[which] for seed in 1:SEEDS]
        @printf("%6d", M)
        for k in WEIGHTS[2:end]
            gains = [base[seed] / cost(build(M, seed), moves(build(M, seed), k))[which] for seed in 1:SEEDS]
            # a run with a zero error estimate has no defined gain
            if all(g -> isfinite(g) && g > 0, gains)
                @printf("  %5.2f ± %3.0f%%", geomean(gains), 100 * spread(gains))
            else
                @printf("%14s", "undefined")
            end
        end
        println()
        flush(stdout)
    end
    return nothing
end

cost(systems[4][2](8, 1), canonical(systems[4][2](8, 1), 1))   # compile
if SETS != "worm"
    for (name, build, Ms) in systems
        scan(name, build, Ms, canonical, 1, "canonical moves, energy")
    end
end
if SETS != "canonical"
    name, build, Ms = systems[4]
    scan(name, build, Ms, worm, 1, "worm moves, energy")
    scan(name, build, Ms, worm, 2, "worm moves, exchange fraction")
end
