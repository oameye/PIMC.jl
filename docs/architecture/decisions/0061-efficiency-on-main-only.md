# 0061: The Efficiency group runs on main only, and each tracked point names its CPU

Status: accepted

## Context

At ce72792 the suite took 19 min per tracked commit and up to 20 min more per pull request.
The Efficiency group was two thirds of it, and the only group whose time scales with the
speed of the runner; every other group runs on a fixed budget per benchmark. Within
Efficiency, 36 % of the time was thermalisation repeated in the untimed setup of every sample,
and the 30 s budget admitted one to three samples depending on that setup rather than on the
measured time. Hosted runners differ in speed by up to 1.77×, and the history could not tell
a runner change from a code change: 35 of 50 tracked commits drew an alert, and the logs did
not name the hardware.

## Decision

- The Efficiency chains are thermalised once, when the suite is built, and every sample runs
  copies of them. One sample is taken: the chains are seeded, so the step count to the
  target is fixed and further samples only add timer noise.
- `benchmark/benchmarks.jl`, which pull requests run, has no Efficiency group; `benchmark/run.jl`,
  which the tracker and `make benchmark` run, adds it. A change of statistical efficiency
  then shows on main one merge later, or in a local `make benchmark`.
- The tracker writes the custom format of github-action-benchmark
  (`customSmallerIsBetter`) instead of the BenchmarkTools JSON of the `julia` tool. Names
  and values are unchanged, so every series continues; the extra field of each point carries
  `Sys.cpu_info()[1].model` beside memory and allocations, and the chart shows it with the
  point.
- The tracker still benchmarks every commit of main, one after another.

## Not adopted

- A small Efficiency subset in pull requests: it keeps a PR-time signal, but at 4 to 8 min per
  revision and on unmatched hardware between PRs it is the most expensive and least
  resolving part of a PR job.
- A fixed hardware SKU (a larger or self-hosted runner): it would make the history
  comparable without the CPU record, at a cost or a maintenance burden the project does not
  carry.
- The CPU model in the benchmark name or as a benchmark of its own: the first splits every
  series at each runner change, the second adds a chart that carries no time.
- Cancelling superseded tracking runs, so that a burst of merges is benchmarked at its newest
  commit only. It saves runner time on bursts, but the history then attributes the changes
  of several PRs to one point; the history audit of 2026-12-05 relied on per-commit points
  to attribute a 22 % loss to #142. With the suite at about 7 min per commit the queue of a
  burst stays short.
