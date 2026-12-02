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

`Displace` does not gain. With long permutation cycles it saves the old action against the few particles outside the cycle but pays for the recomputation inside it (13.7 → 14.6 µs on the contact workload). With a cheap pair action the bookkeeping costs more than the evaluation it saves (243 → 330 ns for two particles with a harmonic pair interaction), so at equal move weights the two smallest harmonic-pair workloads are 7 to 9 % slower per step. The default mixture attempts `Displace` once per M/4 window moves, which is why the end-to-end numbers above still gain.

## Consequences

- Memory is 2 N² M floats for an interacting system (cache and trial buffer) and none otherwise. A neighbour structure is needed before N reaches the thousands.
- A new move must commit its accepted links; `check_invariants` after every step of every workload catches a missing or wrong write, including on the hard-core worm workload.
- A wrong read (an entry of an absent link, a wrong label) leaves the cache itself correct, so `check_invariants` cannot see it. `test/moves/worm_agreement.jl` compares the worm set with the canonical set on three interacting bosons and fails when the worm `Swap` reads the entries of absent links.
- `Displace` evaluates its proposal from the wrapped beads it will store. The golden chains of all workloads are unchanged.

## Not adopted

- A tolerance instead of bit-for-bit equality, which would avoid the recomputation inside a displaced cycle. Near a hard core the action is ill-conditioned, and the exact check is the guard that found the rounding issue in the first place.
- Caching the pair derivative for the energy estimator: it would double the cost of every proposal for an observable taken once in many steps.
