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

### A coarse pair action

The level actions above hold the external potential only. The same move was measured with a pair term at the coarse levels,

    A_k = -Σ_b t_b V(r_b) + Σ_b w_b Σ_q u_d(r_b - r_q(j_b)),

where u_d(r) = `pair_action(U, r², r², 0, τ, λ)` is the diagonal pair action, the action of a link of zero length, of the sampled bead b against every other particle q on its slice j_b. The old path's terms are evaluated alongside the new ones, since the cache holds link actions, not diagonal ones. Three choices of A_k were measured, each valid by the argument above as long as A_k is finite wherever π(X) > 0:

- w_b = t_b/τ: for a primitive pair potential (`HarmonicInteraction`) this is the coarse primitive pair action -t_b U(r), the pair counterpart of the coarse potential action;
- w_b = 1: one diagonal term per sampled bead, whatever its spacing;
- the hard-core test alone: A_k is the potential action, or -Inf when a sampled bead lies inside the hard core of another particle on its slice.

The diagonal sidesteps the support problem of a coarse link: on both contact tables measured, u_d is finite on [a, rmax] (2 × 10⁵ radii; its minimum is -10.96 on `contact_N8_M20` and -2.91 on `hardcore_N16_M20`), while the link through the origin of the same radii, r′ = -r, is `-Inf` on 0.03 % and 58 % of them. That is a check of two tables, not a proof for every table. Stationarity with the move dominating against exact finite-M results (two distinguishable particles, `HarmonicInteraction(2)`, β = 1, M = 10, windows up to 9, four chains of 10⁶ steps with w_b = t_b/τ and four without): |z| ≤ 2.31 for the energy, ≤ 1.53 for ⟨r₁₂²⟩.

Efficiency is 1/(t_step τ_int): t_step is the time per step of the canonical set with the energy every 10 steps (BenchmarkTools minimum over a fixed trajectory, the variants alternated in one session, mean over three thermalised seeds), and τ_int is the integrated autocorrelation time of the energy in steps, from the effective sample size of independent chains of 4 × 10⁵ steps (four per variant) or 10⁶ steps (eight per variant, given with its standard error). Each move was tuned to 60–80 % acceptance. Julia 1.13.4, one thread, on a machine loaded by other jobs (load average 5 to 8 on 12 cores); on `harmonic_N8_M20` the time per step of one seed varied by ×1.7 between rounds, so the minimum over seeds is used there. `harmonic_N8_M20` and `harmonic_N16_M40` are 2D traps (β = 2, λ = 1/2) with `HarmonicInteraction(1)` among N = 8 or 16 particles at M = 20 or 40, a smooth pair potential with every particle in range; they are not shipped workloads.

| workload | Reshape: µs/step, τ_int, window | bisection, potential only | w_b = t_b/τ | w_b = 1 | hard core only |
|---|---|---|---|---|---|
| contact_N8_M20 | 5.34, 75, 19 | ×0.71 (window 12–13) | ×0.67 (9–10) | ×0.75 (11–13) | ×0.72 (12–13) |
| hardcore_N16_M20 | 7.46, 458 ± 28, 7–9 | ×0.87 (5–7) | ×0.78 (5–6) | ×0.89 (5–7) | ×0.91 (5–6) |
| pair_N2_M10 | 0.285, 28, 9 | ×0.83 (9) | ×0.90 (9) | | |
| harmonic_N8_M20 | 1.70, 72, 11–13 | ×1.04 (10–12) | ×0.77 (8–9) | ×0.76 (9–10) | ×1.01 (10–12) |
| harmonic_N16_M40 | 5.38, 202 ± 10, 16–18 | ×1.09 (16–18) | ×1.07 (12–13) | | |

The τ_int of the variants on `harmonic_N16_M40` are 182 ± 6 and 201 ± 6 against 202 ± 10, so both ratios there are within about one standard error of 1. With every window fixed at M - 1 = 19 links instead of tuned (efficiency from the minimum time of the chains themselves), the ratios to `Reshape` are 0.77, 0.61, 0.63 and 0.78 on `contact_N8_M20` and 1.00, 0.73, 0.65 and 0.56 on `hardcore_N16_M20`, in the order of the table.

The pair term makes the coarse levels reject paths that the exact action accepts, as the coarse potential did on the lattice: tuning then settles on shorter windows (9 instead of 13 on the contact gas, 12 instead of 17 on `harmonic_N16_M40`) and τ_int grows. With w_b = t_b/τ the diagonal action of the contact interaction is weighted like a potential, which it is not: its weight per link does not grow with the time step. Even for the harmonic pair, where this weight gives the exact coarse primitive action, the gain is within the noise on 16 particles and a loss of 23 % on 8. The hard-core test alone rejects early only the few proposals whose coarse beads overlap, which the exact action rejects anyway after the early exit below.

### The Lieb-Liniger gas

The measurements above leave out the one-dimensional `LiebLinigerInteraction`, and it is the one interaction whose pair action is known in closed form at every time step. A coarse level can then take the exact pair action of the coarse link itself: for the link of the moved particle between neighbouring sampled beads a and b, t = τ(b - a), against the beads of every other particle q on the same two slices,

    A_k = Σ_coarse links Σ_q pair_action(U, rr, rr′, dd, t, λ) ,

read by `link_geometry` as the fine links are. A path of positive weight has no relative link through contact, so its relative coordinate keeps its side on every slice and no coarse link crosses either; A_k is finite wherever π > 0, as the argument above requires. Every chain counted the old coarse links read as impossible: none. The variants measured are the three of the table above that apply in one dimension (no coarse pair term, which with no potential leaves every coarse level at A_k = 0; the diagonal weighted by t_b/τ; the diagonal weighted by 1) and this exact coarse action. Stationarity with the move dominating against the exact finite-M energy (`trapped_pair`; two distinguishable particles in a trap, g = 2 and g = Inf, β = 1, M = 10, windows of 9, `Displace` at weight 0.1, four chains of 10⁶ steps per variant and coupling): |z| ≤ 2.09 over the 32 chains.

Efficiency as above: t_step from the BenchmarkTools minimum of each of three thermalised seeds over six alternating rounds, averaged over the seeds (Julia 1.13.4, one thread, load average 4 to 12 on 12 cores from other jobs); τ_int of the energy from eight independent chains of 10⁶ steps per variant on another machine, given with its standard error over the chains. Each move tuned to 60–80 %. The shipped workloads are `lieb_liniger_N4_M16` (g = 4) and `tonks_N4_M16` (g = Inf), both at density 2/3, β = 1, M = 16; the others are not shipped: N = 16 and N = 32 at the same density (L = 24, 48; N = 32 at β = 2, M = 32), and two where `Reshape` cannot regrow the whole worldline, colder (g = 4, N = 16, β = 4, M = 64) and denser (g = Inf, N = 16, L = 12, β = 2, M = 32).

| workload | Reshape: µs/step, τ_int, window | bisection, no coarse pair term | w_b = t_b/τ | w_b = 1 | exact coarse pair action |
|---|---|---|---|---|---|
| lieb_liniger_N4_M16 | 2.70, 59 ± 4, 15 | ×0.95 ± 0.13 (15) | ×0.61 ± 0.10 (14–15) | ×0.78 ± 0.09 (15) | ×0.43 ± 0.08 (15) |
| tonks_N4_M16 | 0.90, 51 ± 2, 15 | ×0.88 ± 0.07 (15) | ×0.63 ± 0.04 (15) | ×0.68 ± 0.03 (15) | ×0.50 ± 0.03 (15) |
| Lieb-Liniger, N = 16, M = 16 | 18.2, 165 ± 8, 15 | ×0.91 ± 0.09 (15) | ×0.64 ± 0.04 (14–15) | ×0.77 ± 0.05 (15) | ×0.62 ± 0.04 (15) |
| Tonks, N = 16, M = 16 | 5.17, 229 ± 10, 15 | ×0.93 ± 0.06 (15) | ×0.70 ± 0.04 (15) | ×0.66 ± 0.05 (15) | ×0.58 ± 0.04 (15) |
| Lieb-Liniger, N = 32, M = 32 | 114, 400 ± 30, 30–31 | ×1.03 ± 0.10 (31) | ×0.66 ± 0.06 (15–20) | ×0.78 ± 0.10 (26–29) | ×0.66 ± 0.06 (18–23) |
| Lieb-Liniger, N = 16, β = 4, M = 64 | 62.4, 279 ± 15, 35–38 | ×0.99 ± 0.06 (37–38) | ×0.69 ± 0.05 (20–21) | ×0.86 ± 0.06 (28–32) | ×0.68 ± 0.06 (22–24) |
| Tonks, N = 16, L = 12, M = 32 | 9.41, 1006 ± 61, 7–8 | ×0.99 ± 0.09 (7) | ×0.68 ± 0.06 (5) | ×0.85 ± 0.08 (6–7) | ×0.77 ± 0.05 (5–6) |

The errors are those of the τ_int ratio; the times of the seeds agree to a few per cent. Without a coarse pair term the coarse levels always accept, so the move samples the proposal of `Reshape` level by level: its τ_int agrees with that of `Reshape` and it costs up to 6 % more per step, which is the column of ratios at one within the noise. Every coarse pair term lowers the efficiency, by 14 % to 57 %. At M = 16 both moves regrow the whole worldline (window M - 1) at 82–86 % acceptance, so a coarse level can only add rejections. Where `Reshape` is held below M - 1, colder or denser, the coarse levels shorten the tuned window instead of lengthening it (20–24 links instead of 35–38 at β = 4, 5–6 instead of 7–8 in the dense hard-core gas). The exact coarse action is the best estimate of the marginal of the coarse beads that the interface offers, and it still loses: the coarse levels reject paths that the exact action of the fine path would accept, so at a fixed window the product of the level acceptances is below the single acceptance of `Reshape` (0.75–0.78 against 0.82–0.86 at M = 16), and τ_int grows by 23 % to 38 %. It is also the most expensive per step, with the old path's coarse links evaluated alongside the new ones.

The early exit was measured as `Moves / <move> / <workload>`, base and candidate loaded side by side in one session. On `hardcore_N16_M20` (a ≈ √(2λτ)/3, the largest hard core the contact interaction accepts at that time step): `Displace` ×0.94, `Reshape` ×0.94, `Permute` ×0.89. On `contact_N8_M20` (a ≈ 0.002, overlaps practically never proposed): `Displace` ×1.02, `Reshape` ×1.00, `Permute` ×1.00, within the noise. Acceptance counts are identical, and every golden chain is bit-identical.

## Decision

- `Reshape` keeps its single-stage Lévy bridge. No multilevel move is added: with one canonical window move, a second one that loses on every measured workload would be accumulation.
- A pair sum stops at its first `-Inf` term (`pair_sum_trial!` returns `-Inf`, and `Reshape`, `Permute`, `Displace`, the worm moves and `window_pair_action` stop summing links). The proposal then has weight zero whatever the remaining terms are, so the decision is unchanged; the Metropolis test is still called, so the random-draw order is unchanged too.
- The workload `hardcore_N16_M20` covers the regime where proposals overlap, so the benchmarks and gates exercise the early exit.

## Not adopted

- **Bisection replacing the internals of `Reshape`**: slower end to end by ×1.28 on the lattice and no better on the contact gas (above), and it would change the random-draw order of every golden chain.
- **Bisection as a separate move**: the same numbers, and two window moves of one meaning.
- **A coarse pair action at 2^k τ, or the τ action on a coarse link**: a pair propagator tabulated for τ (`ContactPropagator`) cannot be evaluated at another time step, and on a coarse link it can be `-Inf` where the fine links are allowed, which puts a configuration of positive weight outside the support of A_k and breaks detailed balance.
- **The diagonal pair action at the coarse levels**, weighted by t_b/τ or by 1: valid on the measured tables and stationary, but slower than `Reshape` by 10 % to 33 % on the contact gases, the hard-core gas, the harmonic pair of two particles and 8 particles with a harmonic pair interaction, and equal within the noise (×1.07 ± 0.06) on 16 such particles (Measured, above).
- **The exact pair action at the coarse step**, available in closed form for `LiebLinigerInteraction`: valid and stationary, but slower than `Reshape` by 23 % to 57 % on the shipped Lieb-Liniger and Tonks workloads and on five larger, colder or denser 1D gases (Measured, above).
- **A hard-core overlap test at coarse levels**: valid (an overlap makes the exact action `-Inf`), measured on top of the potential levels: ×0.72 on the contact gas and ×0.91 on the hard-core gas. At the scattering lengths the contact interaction accepts an overlap is rare, and the early exit in the pair sum already stops the evaluation at the first overlapping link.

The case left open by the first measurement, a smooth pair potential with many particles in range, is `harmonic_N16_M40` above: bisection, with or without the pair term, does not beat `Reshape` by more than the noise there. A larger gain would need a coarse action that estimates the marginal of the coarse beads better than a primitive one, such as a pair action at 2^k τ for every level. The Lieb-Liniger gas has that action without a change of the interface, and with it bisection is slower than `Reshape` by 23 % to 57 % on every system measured, from 4 to 32 particles and in the regimes where `Reshape` cannot regrow a whole worldline (The Lieb-Liniger gas, above).
