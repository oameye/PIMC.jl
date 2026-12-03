# 0029: The stopping rule `Until` of `measure!`

Status: accepted

## Context

`measure!` runs a fixed number of steps. A production run often wants to stop once an observable is known to a given error (issue #58). `measure!` accumulates across calls, so the mechanism is a loop of chunks; the `Efficiency` benchmark had a private one. Stopping the first time an estimated error falls below a target selects runs whose error happens to be small, and a run not much longer than its autocorrelation time reports an error far too small (ADR 0024).

Other drivers: Carlo.jl, ALPS and QMCPACK stop on a sweep count; emcee leaves the chunk loop to the user and recommends a chain length in autocorrelation times; AbstractMCMC takes an `isdone` predicate in place of a sample count.

## Decision

- A stopping rule is an object, `Until(done; chunk, min_steps)`, passed to `measure!` as a fourth argument: `measure!(s, moves, observables, rule; steps, every = 10)`. Without a rule `measure!` runs `steps` steps; with one, `steps` is the most it runs, and it stops at the first check where `done(observables)` holds. `steps` keeps one meaning in both forms, the length budget of the call. The condition comes first in `Until` so that a `do` block can supply it.
- `chunk` and `min_steps` are fields of the rule, not keywords of `measure!`: they mean something only together with the condition. The rule validates them once, when it is built, and can be passed to any number of calls. `every` stays a keyword of `measure!`, because it schedules the samples, not the stop; `measure!` checks that `chunk` is a multiple of it, so that the chunks make the same chain and the same samples as one plain call of the same length. The last chunk is shortened to `steps`.
- The condition is a predicate of the observables as passed (a tuple or a named tuple), called between chunks only. Each chunk is an ordinary `measure!` call, so the Monte Carlo path is unchanged, allocation-free and statically dispatched; the condition is a type parameter of the rule. It must depend on the observables alone and change nothing.
- `thermalise!`, `measure!` and `to_sector!` return `nothing`. They change the system, the moves and the observables, and returning one of the three would single it out. Whether a run stopped on its rule is `done(observables)` afterwards, since the condition is also checked after the last chunk.
- The guards: `min_steps`, the steps measured before the first check, and `steps`, the cap, are both required. A default floor would be a number fixed in the package for every system, and an unstated cap would let a run go on without bound.
- The floor that calibrates the error is stated by the condition, as `effective_samples >= 200` (ADR 0024): only the condition knows which observable it stops on. The docstring says so and quantifies what is left of the selection bias with it, measured by `test/observables/stopping_rule.jl` against fixed-length chains of the same seeds.

Considered and not adopted:

- A separate verb, `measure_until!(done, s, moves, observables; chunk, min_steps, max_steps) -> Bool`. It measures as `measure!` does, so a second name gives one meaning two verbs, and it returned a `Bool` where `measure!` returned the system.
- `measure!(done, s, moves, observables; steps, chunk, min_steps)`, dispatching on a leading function. It keeps one verb, but `chunk` and `min_steps` become keywords of `measure!` that mean nothing without the condition, and they are checked on every call.
- `steps` inside the rule. The length of a run would then sit in a different place in each form, and a rule could not be reused with another budget.
- Returning the system, or a struct with the steps taken. Nothing reads the system from the call, and a caller that needs the count can keep it in its condition.
- A minimum in effective samples enforced by the rule. It would have to pick an observable and require `estimate` of it, which `Density` and user observables need not have.
- A per-step callback. Per-sample logic belongs in a user observable with `observe!`.
- A wall-time limit. A seeded run that stops on time is not reproducible.

## Consequences

- The `Efficiency` benchmark calls `measure!` with `Until(one_percent; chunk = 5_000, min_steps = 5_000)` and `steps = 10_000_000`, the chain and the checks of its former loop, so its recorded history stays continuous.
- Measured on one particle in a harmonic trap stopped at a 10 % energy error over 4000 seeds, with the floor of 200 effective samples: pull variance 1.07 and 67 % within one error, against 1.08 and 66 % for fixed-length chains of the median stopping length; the mean pull is shifted by +0.05 errors. Without the floor, checked from the second sample on, 52 % lie within one error instead of 68 %.
