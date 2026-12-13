# 0082: Chemical potential from a target particle number

Status: accepted

## Context

A grand-canonical study at a given density needs the μ at which ⟨N⟩ equals it, which was found
by scanning μ by hand. The `GrandCanonical` ensemble held μ as an immutable field of an immutable
`System`, so no function could change it. DelMaestro's pimc relaxes μ toward a target density
during equilibration (`--relaxmu`).

## Decision

`tune_chemical_potential!(s, moves; target, steps)` is a separate function that changes μ of
`s` and returns it; `chemical_potential(s)` reads it. Each round thermalises at the current μ,
measures ⟨N⟩ with `ParticleNumber`, and stops when |⟨N⟩ - target| is within `tolerance` standard
errors, with at least 200 effective samples. Otherwise μ takes the Newton step
(target - ⟨N⟩)/(β⟨δN²⟩), the inverse of the slope that `Compressibility` estimates, with
|Δβμ| ≤ 2, and bisects the bracket of the target found so far when the step leaves it. The variance
comes from the same histogram as ⟨N⟩, so that ⟨N⟩ = 0 gives a finite step instead of the 0/0 of
κ_T.

μ lives in a `Ref` in `GrandCanonical`, and the `System` constructor takes its own copy, so one
system owns it and no two systems share it. Only `tune_chemical_potential!` writes it, between
rounds, and the samples of a round are discarded when μ moves, so every round is a chain at a
fixed μ with detailed balance. `thermalise!` and `measure!` never change μ: the μ of a
measurement is fixed and readable, as the move sizes are, and the run draws only from the
generator of `s`, so it is reproducible from the seed.

## Not adopted

- **A keyword of `thermalise!`.** It makes μ chain state changed inside a call that otherwise
  tunes numerical parameters of the sampler. μ defines the ensemble, so the result of
  `thermalise!` would no longer be a sample of a known ensemble, and the convergence test needs
  rounds of its own with discarded samples.
- **A function returning μ for the user to rebuild the system with.** It needs a system factory
  as argument, or a copy of a system, and a second construction path.
- **Stochastic approximation with μ changing during one chain.** Each step breaks detailed
  balance for the fixed-μ ensemble and has no stopping rule in standard errors.
