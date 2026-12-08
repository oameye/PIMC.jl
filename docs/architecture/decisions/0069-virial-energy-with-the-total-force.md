# 0069: The virial energy under Takahashi-Imada with a pair potential, from the pair Hessian

Status: accepted; completes ADR 0066

## Context

ADR 0066 refused `VirialEnergy` for the Takahashi-Imada action with a pair potential: the
estimator needs the scaling derivative of the squared total force, which holds the Hessian of
the total potential energy. ADR 0050 measured that the variance of the thermodynamic estimator grows with M on a
stiff core, where the virial estimator of the primitive action pays none. This decision serves
what ships: a harmonic pair potential and a user pair potential that implements
`pair_hessian`, for which the exact finite-M references exist. The stiff-Gaussian efficiency
comparison deferred to #145 is now measured by the benchmark-only user interaction in
`benchmark/efficiency.jl`.

## Decision

`VirialEnergy` is defined for the combination. Its bead term is V + x·∇V/2 and its pair term
the pair virial, as for the primitive action, and each slice adds

    (τ²λ/12) [ 3 Σ_p |F_p|² + Σ_p x_p·H_V(x_p) F_p + Σ_{p<q} U″(r_pq) r_pq·(F_p - F_q) ],

derived in docs/derivations.md §17 from the identity of §9 applied to the slice term
τ 𝒱_j + τ (τ²λ/12) |∇𝒱_j|².

- **Interface.** `pair_hessian(U, rr)` returns U″(r) at |r|² = `rr`, and `has_hessian(U)` (the
  function that declares `hessian!` of a potential, with a method for an interaction, as
  `has_gradient` is) declares it. `pair_hessian` is `public`, and `HarmonicInteraction`
  implements it. The Hessian of an isotropic pair potential acts on the separation as
  ∇∇U(r) r = U″(r) r, so one scalar per pair is enough and the interface stays a function of
  the squared separation, like `pair_gradient`.
- **Check.** `check_virial` asks `has_hessian` of the interaction when the forces are coupled,
  beside that of the potential, and throws an `ArgumentError` at construction of the
  estimator otherwise.
- **Evaluation.** `force_virial` loads every slice from the force cache of 0068, so that
  Σ|F|² and the forces cost nothing, and evaluates N Hessians of V and N(N - 1)/2 pair
  Hessians per slice. Resolved from the types: without coupled forces it returns zero and the
  estimator is the one it was.

## Not adopted

- **The Hessian as a matrix** (`pair_hessian!(H, U, r)`): the interface would be dimension
  dependent and carry a vector, where the scalar U″(r) is all that an isotropic pair potential
  has.
- **Thermodynamic estimator only.** Left as it was, it keeps the variance that 0050 found on a stiff core.

## Consequences

- Cost per sample, `Observables / VirialEnergy / takahashi_pair_N3_M8` tracks it. For trapped
  bosons with `HarmonicInteraction` at M = 20, one sample takes 2.2, 7.4 and 67 µs at N = 3, 8
  and 32, against 0.5, 2.8 and 41 µs for the thermodynamic energy read from the cache, and one
  step of Displace, Reshape and Permute takes 8, 5 and 62 µs: N² pair Hessians per slice, of
  the order of a step at N = 32, which a user takes every `every` steps.
- Tests, against the exact finite-M energy of N bosons with a harmonic pair potential
  (ω′ = √(1 + Nκ), centre of mass replaced) at β = 4, M = 4, κ = 2
  (`test/scenarios/takahashi_imada_virial_total_force.jl`): the pull of the virial energy is
  0.20 for three bosons, 0.73 for two, -1.0 for three with the worm moves, and that of the
  difference to the thermodynamic energy of the same chain is within the errors added in
  quadrature. Removing the term of the trap Hessian shifts the energy by 7 standard errors,
  the pair Hessian by 33, and both by 42. `test/system/action.jl` checks the estimator against
  the formula from the positions of a start, `test/system/interface.jl` the pair Hessian
  against finite differences of the pair potential, and `test/system/virial_total_force.jl`
  the term for a quartic pair potential in one to three dimensions, where the pair Hessian is
  three times the pair gradient and the term is not that of the squared force (for the harmonic
  pair the two coincide by Euler's theorem, which the harmonic tests cannot tell apart),
  against a finite-difference scaling derivative of the squared total force.
- **Stiff-core efficiency.** A user interaction with U(r) = g exp(-r²/2a²), g = 20 and a = 0.25
  supplies its pair gradient, Hessian and virial. The two measured points from ADR 0050 have
  estimated finite-M biases of 0.14 % for the primitive action at M = 256 and 0.28 % for
  Takahashi-Imada at M = 32. The benchmark therefore targets statistical errors of 0.86 % and
  0.72 %, respectively, for the same 1 % total-error target. On Julia 1.13.4 with 12 threads
  on an AMD Ryzen 5 5600X, eight chains give:

  | action | steps summed over seeds | time per step | time to target |
  |---|---:|---:|---:|
  | primitive, `VirialEnergy`, M = 256 | 1,439,000 | 51.6 µs | 74.3 s |
  | Takahashi-Imada, `VirialEnergy`, M = 32 | 1,842,000 | 16.7 µs | 30.7 s |

  At these bead counts the virial estimator makes Takahashi-Imada 2.4 times faster to the
  target. The measured counts and the benchmark implementation are in `benchmark/efficiency.jl`.
