# 0086: Replicas run by an executor, merged by pooling blocks

Status: accepted

## Context

A result is an average over independent chains as often as over one long chain, and the
statistics of independent chains scale linearly with cores (#144). Every `System` owns its
generator and buffers, so independent chains are safe on threads; the driver, the streams
and the merge were missing. The design of #144 (comment of 2026-12-12) fixes the surface:
`Replicas`, executors as types, a merge that pools blocks, and a between-replica error.

ADR 0060 on the branch `gpu-chains` measured chains side by side in one batched layout. Its
numbers bear on the choice of the CPU driver: a batch of one chain takes 1.5 to 2.2 times as
long as a `System` of its own per step (1160 against 654 ns for the trapped pair, 6735 against
4602 ns for eight bosons), the views and the counter-based generator taking the difference, and
a batch of eight chains on eight threads took 2323 ns per step per thread against 711 for
eight `System`s, because the counters, statistics and small buffers of neighbouring chains
shared cache lines. The criterion of #144 was a per-chain throughput within 10 % of R
independent `System`s.

## Decision

**R `System`s on threads is the replica driver.** `Replicas(s, moves; count)` owns `count`
copies of `s` and of `moves`, each a `System` of its own with its own generator, moves, tuned
sizes and statistics. `Chains` stays the GPU launcher only.

**One derivation of every stream.** `replica_seed(seed, r)` maps the pair to the seed of a
`Xoshiro`: three SplitMix64 steps absorb the low word, the high word and the replica index of
the 128-bit seed, two more give 126 bits, and bit 126 is set. SplitMix64 is a bijection of
`UInt64` fixed by its constants, so the derivation is stable across Julia versions, unlike
`hash`. Setting bit 126 puts every replica seed at 2¹²⁶ or above, while the seed of a `System` is a
random 64-bit number by default and a small number by habit: the stream of a replica
coincides with that of a `System` only for a seed chosen at that magnitude, and a replica
seed can be given to `System` to repeat a replica. Replica streams of different
`(seed, r)` are distinct up to the collisions of a 64-bit hash. Nothing depends on the
thread: the generator belongs to the replica, and `threadid()` is never read.

**Executors are types.** `SerialEx()` runs the replicas in order; `ThreadedEx()` starts one
`Threads.@spawn` task per replica inside `Threads.@sync` (Base only). A replica is a task of
seconds to hours that owns all its state, which is the right grain for a task, and the
scheduler places the tasks. Both call the same function per replica and the merge is done by
the caller in the order of the replicas, so the results are bit-identical at any thread count.
Arguments are checked on the first replica before any task starts, so that a bad call throws
an `ArgumentError` at the boundary and not a `TaskFailedException`.

**Copies.** `duplicate` copies a system, its moves and their statistics field by field
through the default constructors, sharing only the immutable setup products (potential,
interaction, action, ensemble). `fresh` does the same for an observable but gives empty
accumulators, and rebinds the `OpenClose` of a G-sector estimator to the one among the
replica's moves. A generic fieldwise copy replaces one method per observable, and a new
observable of the package or of a user needs none, provided its default constructor takes its
fields in order.

**Merge by pooling blocks.** `measure!(r, observables)` measures a `fresh` copy per replica
and pools the copies into `observables` in replica order with `pool!`, a generic fieldwise
merge in which only the accumulators have a method and buffers and moves are skipped.

- `BinningAccumulator`: the block sums of every level add. Level l holds, about the first
  sample, the sum and the sum of squares of the block means of 2^(l-1) samples; moving one
  part to the first sample of the other is exact (Σ(x - c) = Σ(x - a) + k(a - c) and the
  analogue for squares), so the pooled level is the level of all the blocks of both, and the
  blocked error is the largest standard error over the levels with at least 32 pooled blocks.
  Pooling into an empty accumulator copies, so one replica pools to itself bit for bit, and
  a pool of pools equals the pool of all parts up to rounding. The pending half block of an
  odd count is not merged, so a pooled accumulator is read and not pushed to.
- `RatioAccumulator`: its three binning accumulators pool.
- `HistogramAccumulator`: the blocks are brought to the longer block length by adding
  neighbours in groups and then add index by index. The pooled block is a cluster of samples
  of independent runs, and the error of the delta method of `estimate` needs independent
  clusters, not equal ones: the variance of the total is estimated by the sum of the squares of
  the cluster residuals whatever their sizes. Runs of one length pool associatively; runs of
  different lengths, which the Z-only observables of a grand-canonical system have, since they
  skip the samples taken with the worm open, pool to clusters that depend on the order, equal in
  their sums and the sample count and in the statistics of their errors.

**The error between replicas.** A pooled `BinningAccumulator` keeps the number of parts and the sum
and sum of squares of their means about its first sample, so `replica_error(o)`, exported, is
√(s²/R) with s² the unbiased variance of the R replica means. The assumption is that the replicas
are independent, run equally many samples, and estimate the same quantity. It needs nothing of the autocorrelation
within a replica. For ratios the same moments of a, b and a + b give the variance of the
linearised series, as the blocked error does; a derived estimate (the compressibility) goes
through the same function as its `estimate`, so there is one place for each formula. The moments
travel with the accumulator, so the error between replicas survives pooling across processes and offline
merges, which `DistributedEx` and the cluster merge of #144 need. It is defined for the scalar
estimate of an observable; the points of a histogram have the error of their pooled clusters.

**Measured.** On a cascadelake node with 8 threads (`julia -t 8`), steps per second per replica
with 8 replicas on `ThreadedEx` against one `System`: 1444 against 1597 ksteps/s on
`pair_N2_M10` (0.904) and 1004 against 1098 on `worm_N4_M16` (0.914). Replicas built on the
main thread, one after the other, ran at 0.61 and 0.85: the small buffers of neighbouring
replicas shared cache lines, the pitfall of ADR 0060. `Replicas` therefore builds each replica,
and `measure!` each replica's observables, inside the task that runs it. The pooled energy of
128 replicas of two trapped bosons agrees with the exact finite-M value, and the error from the
spread of the replica means is 0.88 of the blocked error on average over 10 seeds (0.75 to
1.0 for 48 replicas, 0.82 to 0.93 for 128): the blocked error is the largest over several
levels and runs about 12 % high.

## Not adopted

- **`Chains` as the CPU driver.** See the numbers above; it also fixes one layout of the memory of a replica that
  threads do not want.
- **OhMyThreads, Polyester, ThreadTeams, `@threads` over replicas.** Chunking, reductions, spinning pools and
  task-local values solve short-iteration problems that a replica does not have. `@threads`
  with the default task generator ties the draws to the thread count.
- **Replicas holding their observables.** The between-replica error would then need the
  replicas, which cannot cross a process boundary cheaply; moments in the accumulator can.
- **A stored list of per-replica accumulators, merged on request.** O(R) memory and an
  unbounded type for `DistributedEx`; the pool is O(levels).
- **`hash((seed, r))` as the derivation.** Not stable across Julia versions.
- **Jumping a single `Xoshiro` stream.** The jump functions are not public.
- **Deepcopy for copies.** It dispatches dynamically and does not trim.
- **A method of `pool!` per observable.** Every observable is accumulators, buffers and setup
  data; the walk over fields is the same for all.

## Consequences

- `Replicas`, `SerialEx`, `ThreadedEx` and `replica_error` are exported; `replica_seed`,
  `pool!` and `AbstractExecutor` are `public`. Observables of a type of your own pool without
  a method when their accumulators are fields.
- Each replica pays its own burn-in. More replicas do not shorten it.
- `Replicas / Threads / <workload>` tracks `measure!` of one replica per thread.
