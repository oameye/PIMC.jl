# 0017: Pair action cache

Status: accepted

## Context

Every move evaluated the pair action of the path it replaces as well as of the proposed one, at the same cost (about 21 ns per contact pair link, about 49 ns with geometry). On the contact workload the pair action was most of every move.

## Decision

`System.pairs[q, p, j]` holds the pair action of the link leaving bead j of particle p against the link leaving bead j of particle q, for every pair of present links. It is symmetric and written only by the mutators in `system.jl`:

- A move evaluates its proposed links into `Workspace.pair_trial` and reads the action of the links it replaces from the cache.
- `commit_pairs!`, `commit_mutual_pairs!` and `commit_worldline_pairs!` store an accepted proposal.
- `exchange_tails!` moves the rows of exchanged tails with their beads.
- `Displace` evaluates the links between two members of the shifted cycle with its proposal, because a common displacement keeps their separations only up to rounding, and `commit_worldline_pairs!` stores them with the links to the other particles.

Entries of a link that is absent in the G sector carry no weight; they are recomputed when the link is created. They hold zero since ADR 0043, so that a commit can skip the particles out of range and a sum over a contiguous column of the cache (`cached_window_action`) reads them as exact zeros without testing which links are present. Pairs beyond the interaction range hold an exact zero. `check_invariants` compares every entry of two present links with the recomputed value bit for bit.

## Measured

Time per step under the default mixture (window moves at weight M/4), Julia 1.13.4, one thread:

| system | before | after | gain |
|---|---|---|---|
| contact, trap, N = 8, M = 20 | 5.36 µs | 3.80 µs | ×1.41 |
| contact, trap, N = 16, M = 40 | 17.1 µs | 12.0 µs | ×1.42 |
| contact, ring lattice, N = 12, M = 40 | 8.20 µs | 6.35 µs | ×1.29 |
| harmonic pair, trap, N = 4, M = 64 | 2.06 µs | 1.76 µs | ×1.17 |
| free, N = 4, M = 16 (no cache) | 194 ns | 194 ns | ×1.00 |

Per attempt on the contact workload: `Reshape` 5.7 → 3.5 µs, `Permute` 3.3 → 2.2 µs, opening a worm 380 → 106 ns.

`Displace` did not gain at first. With long permutation cycles it saves the old action against the few particles outside the cycle but pays for the recomputation inside it (13.7 → 14.6 µs on the contact workload). With a cheap pair action the bookkeeping cost more than the evaluation it saves (243 → 330 ns for two particles with a harmonic pair interaction). The default mixture attempts `Displace` once per M/4 window moves, which is why the end-to-end numbers above still gain.

`Displace` now gains. It wraps every shifted bead once, into `Workspace.moved_cycle`. The potential and the pair links are evaluated from that buffer, and `move_worldline!` copies it on acceptance; before, each bead was wrapped up to four times. It also evaluates the pair links particle by particle (all links of the displaced worldline against one partner, then the next), which skips a partner outside the range once instead of once per link. And `apart` returns at once for an interaction of infinite range. Per attempt, measured in alternating processes:

| workload | cache, before | now | before the cache |
|---|---|---|---|
| contact, N = 8, M = 20 | 13.7 µs | 11.8 µs | 13.2 µs |
| harmonic pair, N = 2, M = 10 | 359 ns | 240 ns | 234 ns |
| `worm_N4_M16` | 1.63 µs | 1.08 µs | |

The figures before the cache were measured at the parent of the commit that introduced it, in the same session; that version also lacked the presence tests of the G sector, which cost about 14 ns on the harmonic pair. The remaining 6 ns there, about 2 %, are the cost of the cache for a cheap pair action: the commit of the accepted links (19 ns per accepted worldline of 10 links) and the trial buffer. They are accepted. Evaluating the old action again instead of reading it would cost more than it saves, and recomputing the entries on acceptance instead of committing them costs 11 ns per link against 2 ns. The pair terms of the acceptance are summed in a different order than before (partner by partner instead of slice by slice); the golden chains are unchanged.

Measured and not adopted for `Displace`:

- Skipping the recomputation of a cycle pair link whose geometry (|r|², |r′|², |r - r′|²) is bit-identical before and after the shift. A common shift leaves 55 % of them identical on the contact workload, but each link then needs a second geometry; the estimated saving is about 3 % of an attempt.
- A tolerance in `check_invariants`, lazy recomputation and a relative storage of cycles: see Not adopted.

### A tolerance in `check_invariants`

Not recomputing the links within a shifted cycle needs `check_invariants` to accept a cache entry that differs from the recomputed action by the rounding of a common shift. Over 2000 random shifts of every particle of thermalised configurations (L = 16, eps(L) = 3.6 × 10⁻¹⁵), a separation changed by at most 4.3 × 10⁻¹⁵. The pair action changed on 27 % of the links of `contact_N8_M20` (largest change 1.6 × 10⁻¹⁵), 12 % of `hardcore_N16_M20` (6.7 × 10⁻¹⁵) and 73 % of `pair_N2_M10` (3.1 × 10⁻¹⁶). A tolerance is sound only if it bounds |u(g′) - u(g)| for every geometry g and every change g′ of that size, for every interaction:

- `NoInteraction`: zero.
- `HarmonicInteraction`: u = -τκ(|r|² + |r′|²)/4 is smooth, and |Δu| ≤ τκ(|r| + |r′|)δ/2 ≤ τκ√d L δ/2 for a change δ of each separation.
- `ContactPropagator`: no bound. Its action has two steps and one singularity, and one unit in the last place can cross each of them:
  - the hard core: u(a², ·) is finite (-10.96 for a link of zero length at contact on `contact_N8_M20`, -2.91 on `hardcore_N16_M20`), and u(prevfloat(a²), ·) = -Inf;
  - the edge of the table: the action is 0 beyond rmax. On `hardcore_N16_M20` (rmax = 2, σ = 0.1) |u(rmax², ·)| reaches 10.2. The height of this step depends on the rmax the user chooses;
  - the edge of the region where the upper-branch propagator ρ₀ + T is negative: there u = log1p(T/ρ₀) → -∞, and |∂u/∂r| grows like 1/e^u. A random search found 2.9 × 10⁶ at e^u = 1.9 × 10⁻⁶ on `contact_N8_M20` and 6.6 × 10⁶ at e^u = 2.3 × 10⁻⁷ on `hardcore_N16_M20`. A tolerance on the weight e^u instead of u removes this one, not the steps.
- A user interaction: the interface admits any function of (|r|², |r′|², |r - r′|²). A rule would be a new contract, a bound on the gradient of the weight with no steps, and the shipped contact propagator does not meet it.

A tolerance of, say, 10⁻¹² in u would pass every case measured, but only because no measured configuration had a separation within a few ulp of a step. That is a probability, not a bound. Within it, the check would also accept a stale entry of the same size from a real bookkeeping error.

What the recomputation cost when it ran after acceptance only (`refresh_cycle_pairs!`, replaced by the fix below), against not recomputing at all, in alternating processes (three rounds, minimum, Julia 1.13.4, one thread, on a machine loaded by other jobs, where rounds varied by up to 40 %):

| workload | `Moves / Displace`, µs/attempt | `Sweeps`, ms per 1000 steps |
|---|---|---|
| contact_N8_M20 | 11.6 → 10.2 (×0.88) | 7.93 → 7.33 (×0.92) |
| hardcore_N16_M20 | 14.8 → 14.6 (×0.98) | 13.8 → 12.9 (×0.94) |
| pair_N2_M10 | 0.243 → 0.237 (×0.98) | 0.406 → 0.386 (×0.95) |
| worm_contact_N4_M12 | 0.984 → 0.952 (×0.97) | 0.836 → 0.770 (×0.92) |
| worm_N4_M16 | 1.07 → 0.89 (×0.83) | 0.548 → 0.491 (×0.90) |

### The pair action within the cycle enters the acceptance

The same steps matter for the acceptance of `Displace`. The move used to take the change of the pair action within the cycle to be zero and recompute those entries after acceptance. At a step that change is not zero. When a separation within the cycle lay within a few ulp of a or of rmax, the move could accept a configuration whose recomputed entry was `-Inf`, or had jumped by up to the height of the table edge. The cache stayed exact, but the acceptance did not.

`Displace` now evaluates every link between two members of the cycle on the wrapped trial positions, before the Metropolis test, and adds u(trial) - u(cached) to its log ratio (`docs/derivations.md` §4). A `-Inf` term makes the proposal impossible and stops the evaluation, like the other pair terms. Each value goes to the trial layers of both members, and `commit_worldline_pairs!` stores it on acceptance. The cache therefore holds exactly what the acceptance used, and it equals the action recomputed from the stored positions bit for bit. Accepted attempts cost what they cost before; rejected ones now pay for the links within the cycle too.

`test/moves/displace_cycle_steps.jl` gives two exchanged particles an interaction that makes a link impossible when the three lowest bits of |r|² are zero, a step every few ulp, with a NaN energy derivative there. In 20 000 `Displace` steps the energy is measured after every step. Before the fix the estimate is NaN, because the move accepts configurations of zero weight. After it the estimate is finite, and `check_invariants` holds at the end.

Cost of the fix, base against fix in alternating processes (four rounds, minimum, Julia 1.13.4, one thread):

| workload | `Moves / Displace`, µs/attempt | `Sweeps`, ms per 1000 steps |
|---|---|---|
| contact_N8_M20 | 11.4 → 13.1 (×1.15) | 7.76 → 8.36 (×1.08) |
| hardcore_N16_M20 | 14.6 → 14.8 (×1.02) | 13.6 → 14.3 (×1.05) |
| pair_N2_M10 | 0.237 → 0.232 (×0.98) | 0.395 → 0.392 (×0.99) |
| worm_contact_N4_M12 | 0.948 → 0.939 (×0.99) | 0.806 → 0.872 (×1.08) |
| worm_N4_M16 | 1.05 → 1.11 (×1.05) | 0.538 → 0.554 (×1.03) |
| grand_canonical_N2_M10 | 0.159 → 0.155 (×0.98) | 0.119 → 0.117 (×0.99) |

The load average was 3 to 7 on 12 cores during the runs. The contact gas pays most because its exchange cycles are long, and the links within a cycle are now evaluated for every rejected proposal as well. That is the price of an exact acceptance.

## Consequences

- Memory is 2 N² M floats for an interacting system (cache and trial buffer) and none otherwise. A neighbour structure is needed before N reaches the thousands.
- A new move must commit its accepted links; `check_invariants` after every step of every workload catches a missing or wrong write, including on the hard-core worm workload.
- A wrong read (an entry of an absent link, a wrong label) leaves the cache itself correct, so `check_invariants` cannot see it. `test/moves/worm_agreement.jl` compares the worm set and the canonical set with the exact finite-M energy, pair distance and cycle-length fractions of three interacting bosons and fails when the worm `Swap` reads the entries of absent links.
- `Displace` evaluates its proposal from the wrapped beads it will store. The golden chains of all workloads are unchanged.

## Not adopted

- A tolerance instead of bit-for-bit equality, which would avoid the recomputation inside a displaced cycle. No sound bound exists for `ContactPropagator`. Its action steps to `-Inf` at the hard core and to 0 at the edge of its table, and its gradient is unbounded where the propagator approaches zero. A rounding of the positions can therefore change a cache entry by any amount, and no rule could cover a user interaction without a new smoothness contract (Measured, above). The exact check is also the guard that found the rounding issue in the first place. Recomputing the links within the cycle after acceptance cost 2 % to 17 % of a `Displace` attempt and 5 % to 10 % of a sweep on the interacting workloads measured. Since the fix above the acceptance itself needs those links, so a tolerance in the check would no longer save their evaluation.
- Refreshing the entries inside a displaced cycle lazily, when a later move first reads them: every read of the cache would test a stale mark, a cost on every move for a saving on one.
- Storing a cycle relative to one bead, so that a common shift keeps its separations exact: it changes the representation that every move and observable reads.
- Skipping the trial buffer and commit for a cheap pair action: the cache must stay exact for the window moves, so the entries would be recomputed on acceptance at the cost of the evaluation they replace.
- Caching the pair derivative for the energy estimator: it would double the cost of every proposal for an observable taken once in many steps.
