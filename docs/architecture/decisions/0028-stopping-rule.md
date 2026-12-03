# 0028: The stopping rule `measure_until!`

Status: accepted

## Context

`measure!` runs a fixed number of steps. A production run often wants to stop once an observable is known to a given error (issue #58). `measure!` accumulates across calls, so the mechanism is a loop of chunks; the `Efficiency` benchmark had a private one. Stopping the first time an estimated error falls below a target selects runs whose error happens to be small, and a run not much longer than its autocorrelation time reports an error far too small (ADR 0024).

Other drivers: Carlo.jl, ALPS and QMCPACK stop on a sweep count; emcee leaves the chunk loop to the user and recommends a chain length in autocorrelation times; AbstractMCMC takes an `isdone` predicate in place of a sample count.

## Decision

- `measure_until!(done, s, moves, observables; chunk, min_steps, max_steps, every = 10) -> Bool`. It calls `measure!` in chunks of `chunk` steps and returns `true` at the first check where `done(observables)` holds, `false` when `max_steps` steps were measured without it. The condition comes first so that a `do` block can supply it.
- The condition is a user function of the observables as passed (a tuple or a named tuple), called between chunks only. Each chunk is an ordinary `measure!` call, so the Monte Carlo path is unchanged, allocation-free and statically dispatched; the condition is a type parameter of the driver.
- `chunk` must be a multiple of `every`, so that the chunks make the same chain and the same samples as one `measure!` call of the same length. The last chunk is shortened to the cap.
- The guards are `min_steps`, the steps measured before the first check, and `max_steps`, a cap the caller must state. Both are required keywords: a default floor would be a number fixed in the package for every system, and an unstated cap would let a run go on without bound.
- The floor that calibrates the error is stated by the condition, as `effective_samples >= 200` (ADR 0024): only the condition knows which observable it stops on. The docstring says so and quantifies what is left of the selection bias with it, measured by `test/observables/stopping_rule.jl`.

Considered and not adopted:

- A method of `measure!` with a condition. It would return a `Bool` where `measure!` returns the system: one verb with two results.
- Returning a struct with the steps taken. A caller that needs the count can keep it in its condition; whether the target was reached is the one result every caller reads.
- A minimum in effective samples enforced by the driver. It would have to pick an observable and require `estimate` of it, which `Density` and user observables need not have.
- A per-step callback. Per-sample logic belongs in a user observable with `observe!`.
- A wall-time limit. A seeded run that stops on time is not reproducible.

## Consequences

- The `Efficiency` benchmark calls `measure_until!` with `chunk = min_steps = 5_000` and `max_steps = 10_000_000`, the chain and the checks of its former loop, so its recorded history stays continuous.
- Measured on one particle in a harmonic trap stopped at a 10 % energy error over 4000 seeds, with the floor of 200 effective samples: pull variance 1.07 and 67 % within one error, against 1.08 and 66 % for fixed-length chains of the median stopping length; the mean pull is shifted by +0.05 errors. Without the floor, checked from the second sample on, 52 % lie within one error instead of 68 %.
