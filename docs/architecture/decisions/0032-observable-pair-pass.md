# 0032: Each observable keeps its own pair pass

Status: accepted

## Context

At one sample every 10 steps the observables take a quarter of the contact workload (N = 8, M = 20), and `ThermodynamicEnergy` is most of that: about 20 µs per sample, of which 18.7 µs is the pair derivative of 518 links in range. The link geometry is 2.7 µs of it; the rest is the evaluation of `pair_action_derivative` for the tabulated contact propagator, which interpolated its two tables at one point by locating the grid cell twice.

## Decision

The contact propagator locates the table cell once (`table_cell`) and interpolates both tables in it. The arithmetic of each interpolation is unchanged, so every value is bit-identical. The energy and `PairDistance` keep separate passes over the pairs.

## Measured

Alternating base and candidate processes, BenchmarkTools minimum, Julia 1.13.4, one thread, contact workload: the energy sample 20.5 to 20.8 µs → 16.7 µs, `pair_action_derivative` 26 → 20 ns, `pair_action` unchanged at 22.5 ns, 1000 steps with observables 9.5 to 9.9 ms → 9.2 to 9.3 ms. A repeat on a second machine (Ryzen 5 5600X) reproduced the energy sample, 20.1 → 16.8 µs, but 1000 measured steps changed by −2 % on `contact_N8_M20` and +0.3 % on `worm_contact_N4_M12`. The decision rests on the faster energy sample, not on an end-to-end speed-up.

## Not adopted

- One pass shared by the energy and `PairDistance`. The distance part of `PairDistance` is 1.6 to 3.3 µs per sample on the contact workload (its histogram is the rest), an upper bound of 3 % of the run, and the sharing would couple two observables that are independent elements of the observable tuple. Under Takahashi-Imada the two read different beads (the energy the beads, `PairDistance` the shifted beads), so they share nothing there.
- Pruning `PairDistance` by the worldline bounds. Its estimate is the mean square distance over every pair, which no bound can skip.
- Carrying the separation of one link into the next inside the energy, which halves the minimum-image evaluations and is bit-identical: −2 % of the pair loop on the contact workload and −10 % (50 ns) on `worm_N4_M16`, against a dim-sized buffer pair in the workspace.
- Reciprocals in place of the divisions by Δr and 4σ: a further −9 % of the pair loop, but it changes the energy and, through `pair_action`, the sampled chain at rounding level, so every contact reference would be re-recorded.
- Caching the pair derivative: ADR 0017.
