# 0017: Pair action cache

Status: accepted

## Context

Every move evaluated the pair action of the path it replaces as well as of the proposed one, at the same cost (about 21 ns per contact pair link, about 49 ns with geometry). On the contact workload the pair action was most of every move.

## Decision

`System.pairs[q, p, j]` holds the pair action of the link leaving bead j of particle p against the link leaving bead j of particle q, for every pair of present links. It is symmetric and written only by the mutators in `system.jl`:

- A move evaluates its proposed links into `Workspace.pair_trial` and reads the action of the links it replaces from the cache.
- `commit_pairs!`, `commit_mutual_pairs!` and `commit_worldline_pairs!` store an accepted proposal.
- `exchange_tails!` moves the rows of exchanged tails with their beads.
- `refresh_cycle_pairs!` recomputes the entries between particles displaced together, because a common displacement keeps their separations only up to rounding.

Entries of a link that is absent in the G sector are stale and never read; they are recomputed when the link is created. Pairs beyond the interaction range hold an exact zero. `check_invariants` compares every entry of two present links with the recomputed value bit for bit.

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

- Skipping the refresh of a cycle pair link whose geometry (|r|², |r′|², |r - r′|²) is bit-identical before and after the shift. A common shift leaves 55 % of them identical on the contact workload, but each link then needs a second geometry; the estimated saving is about 3 % of an attempt.
- A tolerance in `check_invariants`, lazy refresh and a relative storage of cycles: see Not adopted.

## Consequences

- Memory is 2 N² M floats for an interacting system (cache and trial buffer) and none otherwise. A neighbour structure is needed before N reaches the thousands.
- A new move must commit its accepted links; `check_invariants` after every step of every workload catches a missing or wrong write, including on the hard-core worm workload.
- A wrong read (an entry of an absent link, a wrong label) leaves the cache itself correct, so `check_invariants` cannot see it. `test/moves/worm_agreement.jl` compares the worm set and the canonical set with the exact finite-M energy, pair distance and cycle-length fractions of three interacting bosons and fails when the worm `Swap` reads the entries of absent links.
- `Displace` evaluates its proposal from the wrapped beads it will store. The golden chains of all workloads are unchanged.

## Not adopted

- A tolerance instead of bit-for-bit equality, which would avoid the recomputation inside a displaced cycle. Near a hard core the action is ill-conditioned, and the exact check is the guard that found the rounding issue in the first place. The refresh is 6.4 µs for a cycle of 5 on the contact workload, about 14 % of a `Displace` attempt there after acceptance and cycle choice, and nothing for cycles of one.
- Refreshing the entries inside a displaced cycle lazily, when a later move first reads them: every read of the cache would test a stale mark, a cost on every move for a saving on one.
- Storing a cycle relative to one bead, so that a common shift keeps its separations exact: it changes the representation that every move and observable reads.
- Skipping the trial buffer and commit for a cheap pair action: the cache must stay exact for the window moves, so the entries would be recomputed on acceptance at the cost of the evaluation they replace.
- Caching the pair derivative for the energy estimator: it would double the cost of every proposal for an observable taken once in many steps.
