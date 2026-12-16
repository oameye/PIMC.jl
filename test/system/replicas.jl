# Replicas of one setup on an executor: the streams, the merge of accumulators, the
# agreement of the executors to the bit at any thread count, and the energy of the pool and
# its two errors against the exact finite-M energy of two trapped bosons.
using PathIntegralMonteCarlo, Test
using PathIntegralMonteCarlo: BinningAccumulator, RatioAccumulator, HistogramAccumulator, add_numerator!, add_denominator!, end_sample!, pool!, replica_seed
using Random: Xoshiro, randn
include(joinpath(@__DIR__, "..", "helpers", "references.jl"))
include(joinpath(@__DIR__, "..", "helpers", "calibration.jl"))
include(joinpath(@__DIR__, "..", "..", "workloads", "workloads.jl"))

const β, M, κ = 1.0, 10, 2.0
pair(seed) = System(HarmonicTrap(1.0), HarmonicInteraction(κ); N = 2, M, β, L = 16.0, seed, initial_extent = 2.0)
const PAIR_MOVES = (Displace(1.0), Reshape(5), Permute(5))

# Thermalised and measured replicas of the pair; returns the observables and the replicas.
function run_pair(executor; count, steps, seed = 3)
    s = pair(seed)
    r = Replicas(s, PAIR_MOVES; count)
    thermalise!(r; steps = 2_000, executor)
    observables = (ThermodynamicEnergy(s), PermutationCycles(s))
    measure!(r, observables; steps, executor)
    return observables
end

@testset "Replica seeds" begin
    seeds = [replica_seed(7, r) for r in 1:1000]
    @test allunique(seeds)
    @test all(>=(Int128(2)^126), seeds)
    @test replica_seed(7, 1) == replica_seed(7, 1)
    @test replica_seed(7, 1) != replica_seed(8, 1)
    @test replica_seed(-1, 1) != replica_seed(1, 1)
    # recorded values: the derivation is part of the contract, since a result is identified by (seed, replica)
    @test replica_seed(0, 1) == 157491409366093512123529531068755534349
    @test replica_seed(7, 2) == 88767912453973323937545116922923486395
    @test replica_seed(-1, 3) == 166794557578164161309566074021686183808
end

@testset "Replicas share nothing with the system" begin
    s = pair(11)
    moves = (Displace(1.0), Reshape(5), Permute(5))
    r = Replicas(s, moves; count = 3)
    @test length(r) == 3
    before = copy(positions(s))
    thermalise!(r; steps = 500, executor = SerialEx())
    @test positions(s) == before
    @test all(attempts(m) == 0 for m in moves)
    @test_throws ArgumentError Replicas(s, moves; count = 0)
    @test_throws ArgumentError Replicas(s, (); count = 2)
end

@testset "Executors agree to the bit" begin
    serial = run_pair(SerialEx(); count = 4, steps = 20_000)
    threaded = run_pair(ThreadedEx(); count = 4, steps = 20_000)
    for (a, b) in zip(serial, threaded)
        @test isequal(estimate(a), estimate(b))
        @test sample_count(a) == sample_count(b) == 4 * 2_000
    end
    @test replica_error(serial[1]) === replica_error(threaded[1])
    # the same call in a fresh multi-threaded process (1-thread case is verified by SerialEx above)
    code = """
    using PathIntegralMonteCarlo
    s = System(HarmonicTrap(1.0), HarmonicInteraction($κ); N = 2, M = $M, β = $β, L = 16.0, seed = 3, initial_extent = 2.0)
    r = Replicas(s, (Displace(1.0), Reshape(5), Permute(5)); count = 4)
    thermalise!(r; steps = 2_000)
    observables = (ThermodynamicEnergy(s),)
    measure!(r, observables; steps = 20_000)
    e = estimate(observables[1])
    println(reinterpret(UInt64, e.mean), " ", reinterpret(UInt64, e.error), " ", reinterpret(UInt64, replica_error(observables[1])))
    """
    expected = let e = estimate(serial[1])
        "$(reinterpret(UInt64, e.mean)) $(reinterpret(UInt64, e.error)) $(reinterpret(UInt64, replica_error(serial[1])))"
    end
    cmd = `$(Base.julia_cmd()) --project=$(Base.active_project()) -t 4 -e $code`
    @test readchomp(cmd) == expected
end

# The read-out of `o`, or nothing when it refuses for want of samples in the sector it needs.
function read_out(f, o)
    hasmethod(f, Tuple{typeof(o)}) || return nothing
    try
        return f(o)
    catch e
        e isa ArgumentError || rethrow()
        return nothing
    end
end

# Workloads with the G-sector estimators, the histograms, the grand-canonical ratios and the lattice winding.
@testset "Every observable pools, and the executors agree: $name" for (name, build) in pairs(WORKLOADS[(:pair_N2_M10, :free_N4_M16, :worm_N4_M16, :worm_free_N4_M8, :grand_canonical_N2_M10, :takahashi_grand_canonical_pair_N2_M8)])
    results = map((SerialEx(), ThreadedEx())) do executor
        s, moves, observables = build(; seed = 5)
        r = Replicas(s, moves; count = 2)
        thermalise!(r; steps = 300, executor)
        measure!(r, observables; steps = 300, every = 5, executor)
        map(observables) do o
            (sample_count(o), read_out(estimate, o), read_out(distribution, o))
        end
    end
    @test isequal(results[1], results[2])
end

@testset "Pooled energy of two trapped bosons" begin
    exact = exact_energy_2(β, M, 2; κ, bosons = true)
    observables = run_pair(ThreadedEx(); count = 128, steps = 100_000)
    E, C = observables
    @test sample_count(E) == 128 * 10_000
    @test agrees(estimate(E), exact)
    @test agrees(estimate(C), exchange_probability(β, M, 2, κ))
    # The error of the spread of the replica means is that of the blocks. The blocked error is
    # the largest over several levels and runs about 12 % high (0.88 on average over seeds, 0.04 to
    # 0.07 apart), the error of the spread is good to 1/√(2·127) = 6 %.
    for o in (E, C)
        ratio = replica_error(o) / estimate(o).error
        @test 0.8 <= ratio <= 1.25
    end
    # the replica error is an error of the mean: the pull of the energy against the exact one
    @test agrees((estimate(E).mean, replica_error(E)), exact)
end

@testset "Pooling accumulators" begin
    series(seed, n; offset = 0.0) = (rng = Xoshiro(seed); [offset + sin(k / 7) + randn(rng) for k in 1:n])
    function binning(seed, n; offset = 0.0)
        acc = BinningAccumulator()
        foreach(x -> push!(acc, x), series(seed, n; offset))
        return acc
    end
    close(a, b) = all(isapprox.(values(a), values(b); rtol = 1.0e-10))

    # one replica pools to itself, exactly
    a = binning(1, 5_000)
    @test isequal(estimate(pool!(BinningAccumulator(), a)), estimate(a))
    @test_throws ArgumentError replica_error(pool!(BinningAccumulator(), a))

    # a pool of pools is the pool of its parts, whatever the shifts of the parts
    parts = (binning(1, 5_000), binning(2, 5_000; offset = 1.0), binning(3, 5_000; offset = -2.0), binning(4, 5_000; offset = 3.0))
    left = foldl(pool!, parts; init = BinningAccumulator())
    right = pool!(BinningAccumulator(), pool!(binning(1, 5_000), pool!(binning(2, 5_000; offset = 1.0), binning(3, 5_000; offset = -2.0))))
    right = pool!(right, binning(4, 5_000; offset = 3.0))
    pairs_ = pool!(pool!(BinningAccumulator(), pool!(binning(1, 5_000), binning(2, 5_000; offset = 1.0))), pool!(binning(3, 5_000; offset = -2.0), binning(4, 5_000; offset = 3.0)))
    @test close(estimate(left), estimate(right))
    @test close(estimate(left), estimate(pairs_))
    @test replica_error(left) ≈ replica_error(pairs_) rtol = 1.0e-10
    @test length(left) == 20_000
    # the pooled mean is the mean of the means, and the replica error their spread
    means = [estimate(p).mean for p in parts]
    @test estimate(left).mean ≈ sum(means) / 4
    @test replica_error(left) ≈ sqrt(sum(abs2, means .- sum(means) / 4) / 3 / 4) rtol = 1.0e-10

    # ratios
    ratio(seed, n) = (acc = RatioAccumulator(); rng = Xoshiro(seed); foreach(_ -> push!(acc, 1 + randn(rng), 2 + 0.1 * randn(rng)), 1:n); acc)
    r1, r2, r3 = ratio(1, 4_000), ratio(2, 4_000), ratio(3, 4_000)
    @test isequal(estimate(pool!(RatioAccumulator(), r1)), estimate(r1))
    p = pool!(pool!(RatioAccumulator(), r1), pool!(ratio(2, 4_000), ratio(3, 4_000)))
    q = pool!(pool!(pool!(RatioAccumulator(), r1), r2), r3)
    @test close(estimate(p), estimate(q))
    @test replica_error(p) ≈ replica_error(q) rtol = 1.0e-10
    @test estimate(p).mean ≈ 1 / 2 rtol = 0.05
    @test 0.3 < replica_error(p) / estimate(p).error < 3

    # histograms add block by block and keep the count of the samples
    function histogram(seed, n)
        h = HistogramAccumulator(3)
        rng = Xoshiro(seed)
        for _ in 1:n
            foreach(i -> add_numerator!(h, i, i + randn(rng)), 1:3)
            add_denominator!(h, 1, 1.0)
            end_sample!(h)
        end
        return h
    end
    h1, h2, h3 = histogram(1, 700), histogram(2, 700), histogram(3, 700)
    @test isequal(estimate(pool!(HistogramAccumulator(3), h1)), estimate(h1))
    p = pool!(pool!(HistogramAccumulator(3), h1), pool!(histogram(2, 700), histogram(3, 700)))
    q = pool!(pool!(pool!(HistogramAccumulator(3), h1), h2), h3)
    @test length(p) == length(q) == 2_100
    @test close(estimate(p), estimate(q))
    @test estimate(p).mean ≈ [1.0, 2.0, 3.0] atol = 0.15
    # runs of unequal length pool to clusters: the sums and the sample count are exact
    u = pool!(pool!(HistogramAccumulator(3), histogram(4, 700)), histogram(5, 450))
    @test length(u) == 1_150
    @test estimate(u).mean ≈ [1.0, 2.0, 3.0] atol = 0.2
    @test all(0.5 .< estimate(u).error ./ estimate(p).error .< 2)
    @test_throws ArgumentError pool!(HistogramAccumulator(3), HistogramAccumulator(4))
end

@testset "Arguments are checked where they enter" begin
    s = pair(1)
    r = Replicas(s, PAIR_MOVES; count = 2)
    observables = (ThermodynamicEnergy(s),)
    @test_throws ArgumentError thermalise!(r; steps = -1)
    @test_throws ArgumentError measure!(r, observables; steps = -1)
    @test_throws ArgumentError measure!(r, observables; steps = 10, every = 0)
    @test_throws ArgumentError replica_seed(1, 0)
    @test_throws ArgumentError replica_error(observables[1])
    # a grand-canonical system is thermalised with OpenClose
    g = System(NoPotential(); N = 0, M = 8, β = 1.0, L = 4.0, dim = 1, ensemble = GrandCanonical(-1.0; capacity = 3), seed = 2)
    @test_throws ArgumentError thermalise!(Replicas(g, (Displace(1.0),); count = 2); steps = 10)
    # an observable of another shape than the system
    other = System(HarmonicTrap(1.0); N = 3, M = 8, β = 1.0, L = 8.0, seed = 4)
    @test_throws ArgumentError measure!(r, (PermutationCycles(other),); steps = 10)
end
