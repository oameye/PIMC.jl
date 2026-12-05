# 0061: One benchmark suite, one configuration, one benchmark per code path, efficiency first

Status: accepted

## Context

At ce72792 the suite held 317 benchmarks: every Moves, Sweeps and Observables benchmark ran
on every workload, and the Efficiency group timed 25 systems to a target error. It took
19 min per tracked commit and up to 20 min more per pull request. Pull requests ran it
through AirspeedVelocity, the tracker through `benchmark/run.jl`, and the two did not take
the same measurement: the tracker tuned the evaluations of every benchmark and recorded the
minimum on one thread; AirspeedVelocity did not tune (nanosecond benchmarks ran at one
evaluation, at the timer floor), showed the median, passed no thread flags and built its own
environment. Its installation alone took 2.3 min of a PR job.

The speed that matters to a user is the wall time to an error bar, and the Efficiency group
was the only measurement of it. As defined it could not resolve 10 %. The step count to a
fixed error varies from seed to seed with a coefficient of variation of 9 to 18 % (16 seeds
of 9 workloads on the cluster), so a sum over three seeds moves by 5 to 10 % whenever a
change alters the draw order, which seven of the tracked commits did. Longer runs do not
help: the error of the blocking estimator has a floor of about √(2/32) relative error,
whatever the run length (`src/accumulator.jl`). Its time also carried the speed of the runner,
which differs by up to 1.77× between hosted runner classes, and by family-dependent factors
of up to 2, so no reference kernel can normalise it.

Most per-workload benchmarks timed the same code on another system. A contact-only suite
would still have missed real changes: #43 slowed the unpruned all-pairs path of the
harmonic interaction by ×1.48 while it sped up contact by ×0.63, and #107 moved the hard-core
early exits by ×1.33 with nothing else showing it.

## Decision

- **One suite, one configuration.** Pull requests and the tracker run the same suite through
  the same entry point, `benchmark/run.jl`, with the same flags
  (`--threads=auto --gcthreads=1`). A PR runs its base and its head one after the other on
  one runner, both through the head's `run.jl` and benchmark environment, each with its own
  `benchmarks.jl` and workloads, and `benchmark/compare.jl` writes the table to the job
  summary. Report only. Every diagnostic benchmark fixes its evaluations; nothing is tuned.
- **Efficiency is the headline.** Seven systems, each with a default move set and an estimate
  to a fixed relative error (1 %; 2 % for ⟨N⟩ and the ring lattice): the ring lattice of the
  thesis with contact under the Takahashi-Imada action (N = 20), a trapped contact gas under the worm moves, helium on the
  squared Aziz table under the worm moves, ⟨N⟩ of a dense grand-canonical contact cloud, the
  deep primitive lattice, the default setup with the harmonic interaction, and the
  Lieb-Liniger gas, the research line of the package in one dimension. Each gives three
  numbers:
  - the steps to the target summed over 8 seeds, each chain thermalised once and run to the
    target on the threads of the process. A count does not depend on the hardware or on the
    threads. The sum has a seed error of 3 to 6 %, which is recorded with it, so 10 % is two
    to three errors on every system;
  - the time per step, the minimum over three runs of one fixed segment of the first chain on
    one thread, deterministic to about 1 %;
  - the time to target, their product.

  When base and head give the same count on every seed the trajectory is unchanged, and the
  comparison says so: the change of the time to target is then that of the time per step,
  which is how most performance changes arrive.
- **One diagnostic benchmark per code path.** A move on each pair action it branches on
  (harmonic over all pairs, pruned contact, the squared 3D table, the worm moves in a
  grand-canonical trap, Takahashi-Imada, hard-core early exits, the 3D inverse square); each
  estimator once, the G-sector ones on a worm of gap one selected with `worm_gap`; end-to-end
  sweeps only of systems no Efficiency system covers; the near-list and all-pairs scaling; the
  kernels and the prepared tables. Benchmarks pick their systems from `workloads/workloads.jl`
  by name, so a system a benchmark needs is also under the inference, allocation, golden and
  trim checks. Chains are thermalised once when the suite is built and every sample runs a copy;
  grand-canonical starts are closed at the particle number they were built with.
- **A new benchmark only for a new code path**: a new `pair_action` method (interaction family,
  and dimension where the method branches on it), a new `attempt!` method (move and
  ensemble), a new `observe!` method, a new action or a new prepared table. A review checks
  this; no gate can.
- **The tracker records the CPU model** of each point in its extra field
  (`customSmallerIsBetter` format of github-action-benchmark). Times are compared between
  points of one CPU model, step counts between any two. It raises no alert: a change of
  runner moves every time. The history restarts under a new set name in the same `data.js`;
  the old series stay readable.
- The tracker still benchmarks every commit of main, one after another.

## Not adopted

- **Efficiency on main only**, with pull requests running the diagnostics alone. It halves the
  PR job, but a change of statistical efficiency, the property the package optimises, would
  show one merge late, on unmatched hardware, and the PR and the tracker would run different
  suites. With step counts on the runner's threads the group costs about 3 min per revision.
- **Benchmarking every workload in every category.** It made 317 benchmarks, most of which
  timed one code path on several systems; their number, not their coverage, set the CI time.
  Per-move timings on rarer interactions and the many-image regime for most estimators are
  given up.
- **AirspeedVelocity on pull requests.** It cannot carry step counts, takes a different
  measurement from the tracker (no tuning, median, no thread flags, its own environment) and
  costs 2.3 min of installation per job.
- **Efficiency as time at fixed seeds, or as error × √time at a fixed step count.** The first
  conflates the seed spread with the code; the second is about 25 % noisier than the step count
  to a target at comparable cost, and does not improve with run length.
- **Normalising times by a kernel run in the same job.** Runner class factors differ by family
  (1.28 for Efficiency, 1.33 for Kernels, up to 2 for other families), so the residual would be
  as large as the effects sought. Step counts need no normalisation and times are compared
  within one PR job or between points of one CPU model.
- **A fixed hardware SKU** (a larger or self-hosted runner): it would make the history
  comparable without the CPU record, at a cost or a maintenance burden the project does not
  carry.
- **Cancelling superseded tracking runs**, so that a burst of merges is benchmarked at its
  newest commit only. It saves runner time on bursts, but the history then attributes the
  changes of several PRs to one point.
