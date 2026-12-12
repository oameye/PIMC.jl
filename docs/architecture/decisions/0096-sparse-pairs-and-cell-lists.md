# 0096: Uncached pair evaluation and linked cell lists for large N

Status: accepted

## Context

`System` allocated three dense $O(N^2)$ buffers for every interacting simulation: `pairs` ($N \times N \times M$ floats), `work.pair_trial` ($N \times M \times N$ floats), and `work.partners` ($N \times N$ integers). For small systems ($N \le 64$) these tables fit in L2/L3 cache and avoid recomputing old pair links on each move. At large $N$ they become a hard memory wall: $N = 64, M = 16$ uses 1.15 MB per chain, $N = 1024, M = 16$ requires 277 MB, and $N = 8192, M = 64$ requires 69.3 GB for a single chain.

At the same time, ADR 0043 introduced near lists (`work.near`) to restrict per-link loops to particles in range, while keeping an $O(N)$ distance scan in `mark_within!` and `Displace`. That scan was only 11 to 13% of a sweep at $N = 256$, so ADR 0043 declined a spatial index at the time. At $N = 1024$ to $4096$, however, the $O(N)$ scan grows to microseconds per move and becomes a bottleneck alongside the dense memory wall.

## Measured

Benchmarked on an AMD Ryzen 5 5600X (single thread, Julia 1.13.5) for a 2D `ContactInteraction(1.0; rmax = 1.5, ngrid = 24)` gas in a periodic box at fixed density $\rho = 1/4$ ($L = \sqrt{4N}$), $\beta = 2.0$, $\lambda = 0.5$, `canonical_moves`.

### Memory footprint of `System(...)`

| $N$ | $M$ | `cache_pairs = true` (MB) | `cache_pairs = false` (MB) | Reduction |
|---:|---:|---:|---:|---:|
| 16 | 16 | 0.088 | 0.020 | 4.3x |
| 64 | 16 | 1.148 | 0.067 | 17.2x |
| 256 | 16 | 17.562 | 0.252 | 69.6x |
| 1024 | 16 | 276.8 (est.) | 0.995 | 278.2x |
| 4096 | 16 | 4429.2 (est.) | 3.970 | 1115.6x |
| 8192 | 64 | 69256.3 (est.) | 26.823 | 2582.0x |

### Throughput crossover: `cache_pairs = true` vs `false` ($M = 16$)

| $N$ | `cache_pairs = true` (steps/s) | `cache_pairs = false` (steps/s) | Ratio |
|---:|---:|---:|---:|
| 8 | 859 177 | 692 494 | 0.81x |
| 32 | 246 367 | 209 123 | 0.85x |
| 64 | 180 857 | 159 892 | 0.88x |
| 256 | 156 687 | 158 380 | 1.01x |

At $N \le 64$, the dense pair cache fits inside L2/L3 cache and yields a 12 to 19% speed-up. By $N = 256$ (17.6 MB dense tables), cache misses offset the saved evaluations and `cache_pairs = false` matches or exceeds cached throughput while using 70x less memory.

### `mark_within!` latency: $O(N)$ scan vs linked cell list ($M = 16$)

| $N$ | `ncells` per axis | $O(N)$ scan (ns) | `CellList` (ns) | Speed-up | Full run (`cache_pairs = false`, steps/s) |
|---:|---:|---:|---:|---:|---:|
| 64 | 10 | 203.6 | 399.0 | 0.51x | 157 589 |
| 256 | 21 | 1000.9 | 350.2 | 2.86x | 152 549 |
| 1024 | 42 | 3423.0 | 360.8 | 9.49x | 79 082 |
| 4096 | 85 | 17971.4 | 222.5 | 80.76x | 23 862 |

At $N = 64$ (`ncells = 10`, reach $k = 3$), the $(2k + 1)^2 = 49$ visited cells cover 49% of the grid, making pointer traversal and sorting slower than a contiguous 64-particle scan. Restricting the cell-list path to queries where $4 (2k + 1)^d \le \text{ncells}^d$ (at most 25% of the grid) keeps the fast linear scan at $N = 64$ while retaining the 2.9x to 80.8x speed-up at $N \ge 256$.

## Decision

1. **Optional pair cache (`cache_pairs::Bool` on `System`):**
   - `System` keeps the same concrete array field types with no new type parameters and no `Union` types.
   - `pair_cached(s) = !isempty(s.pairs)` selects the cached or on-the-fly path.
   - By default, `cache_pairs` is `true` for interacting systems when `s.pairs` fits within `PAIR_CACHE_MAX_BYTES = 2_097_152` bytes (2 MiB, covering up to $N = 32, M = 256$ or $N = 64, M = 64$, matching the measured cache crossover and keeping all small-$N$ workloads unchanged), and `false` above that budget. Callers may also set `cache_pairs = false` explicitly at any $N$.
   - When `!pair_cached(s)`: `s.pairs`, `s.work.pair_trial`, and `s.work.partners` are allocated empty (`0 x 0 x 0` / `0 x 0`); `cached_pair_sum`, `cached_window_action`, `Displace`, and `Permute` evaluate old pair actions directly via `pair_link` in the same ascending particle order; `pair_sum_trial!` skips writing `pair_trial`; and all pair-cache commit/clear/relabel routines are no-ops.

2. **Worldline-centre linked cell list (`CellList`):**
   - `System` owns a concrete `CellList` (`ncells`, `inv_cell`, `head`, `prev`, `next`, `cell`, `max_radius::FloatRef`), active (`ncells >= 4`) only when `pruned(s)` holds and $1 \le \text{dim} \le 3$.
   - Cell width is `max(interaction_range(U), sqrt(2 * λ * β))`, with `ncells` capped so `length(head) <= min(65_536, 4 * capacity)` (at most 512 KiB even for small $N$ in a large trap box).
   - Each present worldline $p \in 1:N$ is stored in the doubly-linked list of its centre bead `s.r[:, centre_slice(s), p]`, maintained in $O(1)$ inside `refresh_bounds!` and `relabel_last!`. `max_radius[]` tracks the exact maximum of `s.radius[1:N]` in $O(1)$ amortized time.
   - In `mark_within!(s, centre, R)` (and in `Displace` when `cells_active(s)`), the integer cell reach is `k = floor(Int, D * inv_cell * (1 + 1e-9)) + 1` with `D = R + interaction_range(U) * (1 + 1e-9) + max_radius[]`. Because any cell at periodic offset $\ge k + 1$ has minimum distance $\ge k / \text{inv\_cell} > D$, zero false prunes are mathematically guaranteed.
   - When `2k + 1 < ncells` and `4 * (2k + 1)^dim <= length(head)`, `mark_within!` visits only the $(2k + 1)^d$ periodic neighbor cells and insertion-sorts `s.work.near[1:n]` in ascending order, producing a bit-identical near list to the $O(N)$ scan.
   - `check_invariants(s)` verifies `max_radius[]`, cell membership of every present particle, empty unused slots, and doubly-linked list integrity.

## Not adopted

- **Per-slice cell list:** Rejected for the reasons given in ADR 0043: updating one cell entry per bead on every accepted move adds $O(1)$ work per bead at all $N$, and per-slice pruning changes summation order in `Displace`.
- **Type parameter or `Union` for optional `pairs`:** Violates the concrete-fields, no-`Union`, and `juliac --trim=safe` rules and doubles method specialization.
- **Sparse hash or CSR pair cache:** Adds hash/reallocation complexity and pointer chasing on every update, while direct on-the-fly evaluation over the short near list already matches cached throughput once the dense cache exceeds L3.

## Consequences

- Memory for large interacting systems drops from $O(N^2 M)$ to $O(N M)$ (26.8 MB vs 69.3 GB at $N = 8192, M = 64$).
- Neighbor discovery in `mark_within!` and `Displace` drops from $O(N)$ to $O(1)$ at fixed density (80.8x faster at $N = 4096$).
- Both `cache_pairs = false` and `CellList` preserve bit-identical Markov chains relative to cached brute-force evaluation across canonical, worm, and grand-canonical ensembles; all recorded golden files remain unchanged.
