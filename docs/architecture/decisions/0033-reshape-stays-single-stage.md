# 0033: Reshape stays single-stage; pair sums stop at the first impossible link

Status: accepted

## Context

`Reshape` samples its window as one Lévy bridge and evaluates the potential and the full pair action of the window before a single accept/reject. Multilevel bisection (Ceperley, Rev. Mod. Phys. 67, 279 (1995); `BisectionMove` of DelMaestroGroup/pimc) samples the window level by level and rejects a bad coarse path before its fine beads are drawn and evaluated. Issue #37 asked whether it pays here, and whether a proposal should stop being evaluated once a pair term is `-Inf`.

### The multilevel acceptance

Split the window of m links recursively: an interval [a, b] with b - a ≥ 2 gets the bead c = ⌊(a + b)/2⌋, sampled from the free bridge between a and b (mean x_a + (c - a)/(b - a)(x_b - x_a), variance 2λτ(c - a)(b - c)/(b - a) per coordinate). Level k samples the midpoints of all intervals left by level k - 1, until every interval is one link (level ℓ). By the Markov property of the Brownian bridge the levels together sample the free bridge B of derivations §3, so the kinetic part cancels as in `Reshape`.

Let A_k(X) be any level action that is a function of the configuration and finite wherever π(X) > 0, with A_0 = 0 and A_ℓ the exact window action -τ ΣV + Σu. Level k is accepted with

    a_k(X → X′) = min(1, exp[(A_k(X′) - A_k(X)) - (A_{k-1}(X′) - A_{k-1}(X))])

and a rejection at any level rejects the move. The reverse move visits the same levels, so Π_k a_k(X → X′)/a_k(X′ → X) = Π_k exp[ΔA_k - ΔA_{k-1}] = exp(ΔA_ℓ) = π(X′)/π(X) × (kinetic ratio, cancelled by T). Detailed balance holds for every choice of A_k. The coarse action measured was the primitive one on the sampled beads, A_k = -Σ_b t_b V(r_b) with t_b = τ(b₊ - b₋)/2 for the neighbouring sampled beads b±; t_b = τ at level ℓ. A pair term at coarse levels was not included: a pair propagator tabulated for τ (`ContactPropagator`) can be `-Inf` on a coarse link whose fine links are allowed, which would put a configuration of positive weight outside the support of A_k and break the ratio above.

The move was implemented with the same window choice and tuning as `Reshape` and passed stationarity with the move dominating the chain against exact finite-M results (one trapped particle at β = 1, M = 10 and β = 4, M = 16 with windows up to M - 1; two particles with `HarmonicInteraction(2)`, energy and ⟨r₁₂²⟩): |z| ≤ 1.65. Mutations failed that test: dropping the previous level's factor at the last level (24σ, 13σ, 14σ), and a level action holding only the beads of the current level (25σ, 16σ, 14σ, 12σ).

## Measured

Julia 1.13.4, one thread, on a shared machine. Moves alone at a fixed largest window W, BenchmarkTools minimum, `Reshape` and bisection alternated in one session; cost per accepted move = time per attempt / acceptance:

| workload | W | Reshape: µs/attempt, acc, µs/accepted | bisection: µs/attempt, acc, µs/accepted |
|---|---|---|---|
| lattice_N16_M100 | 10 | 0.325, 0.944, 0.344 | 0.451, 0.897, 0.503 |
| | 20 | 0.552, 0.896, 0.616 | 0.755, 0.770, 0.981 |
| | 40 | 1.000, 0.823, 1.215 | 1.099, 0.577, 1.905 |
| | 80 | 1.888, 0.731, 2.581 | 1.293, 0.361, 3.579 |
| contact_N8_M20 | 5 | 1.461, 0.907, 1.610 | 1.434, 0.881, 1.627 |
| | 10 | 2.260, 0.827, 2.732 | 2.105, 0.757, 2.780 |
| | 19 | 3.726, 0.712, 5.231 | 2.932, 0.576, 5.089 |
| takahashi_lattice_N16_M25 | 10 | 0.431, 0.782, 0.551 | 0.440, 0.577, 0.762 |
| | 20 | 0.735, 0.683, 1.076 | 0.607, 0.362, 1.674 |

End to end, the time for the canonical set to bring the energy to 1 % (as `Efficiency / Energy to 1 %`), summed over six seeds, with the window move either `Reshape` or bisection:

| workload | tuned windows (60–80 %) | same window as tuned `Reshape` |
|---|---|---|
| lattice_N16_M100 | 25.6 s vs 32.8 s (bisection ×1.28 slower; windows 62–71 vs 24–28) | 22.7 s vs 29.5 s (×1.30 slower; acceptance 0.76 vs 0.41) |
| contact_N8_M20 | 10.5 s vs 11.4 s (×1.09 slower) | 8.73 s vs 8.53 s (×0.98, within noise) |

The coarse levels save evaluations but reject paths that the exact action would accept: on the lattice the coarse primitive action at 2^k τ is a poor estimate of the marginal of the coarse beads, and the product of the level acceptances falls well below the single acceptance of `Reshape`, which stays at 73 % even for windows of 80 links. Bisection wins only where `Reshape` already regrows the whole worldline (contact, W = M - 1), and there by less than the noise.

The early exit was measured as `Moves / <move> / <workload>`, base and candidate loaded side by side in one session. On `hardcore_N16_M20` (a ≈ √(2λτ)/3, the largest hard core the contact interaction accepts at that time step): `Displace` ×0.94, `Reshape` ×0.94, `Permute` ×0.89. On `contact_N8_M20` (a ≈ 0.002, overlaps practically never proposed): `Displace` ×1.02, `Reshape` ×1.00, `Permute` ×1.00, within the noise. Acceptance counts are identical, and every golden chain is bit-identical.

## Decision

- `Reshape` keeps its single-stage Lévy bridge. No multilevel move is added: with one canonical window move, a second one that loses on every measured workload would be accumulation.
- A pair sum stops at its first `-Inf` term (`pair_sum_trial!` returns `-Inf`, and `Reshape`, `Permute`, `Displace`, the worm moves and `window_pair_action` stop summing links). The proposal then has weight zero whatever the remaining terms are, so the decision is unchanged; the Metropolis test is still called, so the random-draw order is unchanged too.
- The workload `hardcore_N16_M20` covers the regime where proposals overlap, so the benchmarks and gates exercise the early exit.

## Not adopted

- **Bisection replacing the internals of `Reshape`**: slower end to end by ×1.28 on the lattice and no better on the contact gas (above), and it would change the random-draw order of every golden chain.
- **Bisection as a separate move**: the same numbers, and two window moves of one meaning.
- **A coarse pair action** (the pair action at 2^k τ, or a diagonal pair action as an effective potential): its support can be smaller than that of the exact action for a tabulated pair propagator, which breaks detailed balance, and the contact workloads, where it would matter, already gain nothing from the potential levels.
- **A hard-core overlap test at coarse levels**: valid (an overlap makes the exact action `-Inf`), but at the scattering lengths the contact interaction accepts an overlap is rare, and the early exit in the pair sum already stops the evaluation at the first overlapping link.

Bisection may pay where the exact action is expensive and the coarse action accurate, e.g. a smooth pair potential with many particles in range. That is a new measurement, not a reason to keep the move now.
