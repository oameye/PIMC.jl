# 0100: Cell-list-guided Swap partner selection and O(N) energy observables

Status: accepted

## Context

ADR 0096 introduced uncached pair evaluation (`cache_pairs = false`) and a worldline-centre linked cell list (`CellList`), bringing memory from $O(N^2 M)$ to $O(N M)$ and `mark_within!` / `Displace` neighbor discovery from $O(N)$ to $O(1)$ at fixed density. Two remaining $O(N)$ / $O(N^2)$ bottlenecks limited large-$N$ worm simulations and measurements:

1. **`Swap` partner selection and `predecessor`:** `attempt!(::Swap, ::System)` scanned all $N$ particles twice per attempt (once to build $\Sigma$ around the worm head $x_h$, and once to build $\Sigma'$ around the proposed new head $x_\delta$). At $N = 4096$, a single `Swap` attempt took 550 us even though only a handful of particles sit within the free-propagator Gaussian width $\sigma = \sqrt{2 \lambda m \tau}$ of the worm head. In addition, `predecessor(s, p)` performed an $O(N)$ linear scan over `s.next`.
2. **Energy observables:** `thermodynamic_energy` looped over all $N(N - 1)/2$ pairs calling `apart`, taking 49.7 ms per call at $N = 4096$. `virial_energy` and `slice_force_scaling` looped over all $N(N - 1)/2$ pairs on every slice without spatial indexing, taking 287 ms per call at $N = 4096$.

## Measured

Benchmarked on a single thread (Julia 1.13.5) for a 2D `ContactInteraction(1.0; rmax = 1.5, ngrid = 24)` gas at fixed density $\rho = 1/4$ ($L = \sqrt{4N}$), $M = 16$, $\beta = 2.0$, $\lambda = 0.5$, `cache_pairs = false` (and a 2D compactly supported pair potential in `HarmonicTrap(0.5)` for `VirialEnergy`):

### `Swap(4)` latency (us/move)

| $N$ | `ncells` per axis | Full $O(N)$ scan (us) | `CellList` $O(1)$ (us) | Speed-up |
|---:|---:|---:|---:|---:|
| 256 | 21 | 35.65 | 3.22 | 11.1x |
| 1024 | 42 | 136.50 | 3.06 | 44.6x |
| 4096 | 85 | 550.00 | 2.76 | 199.4x |

### `ThermodynamicEnergy` pair-sum latency (us/call)

| $N$ | Pre-PR $O(N^2)$ `apart` scan (us) | `CellList` $O(N)$ (us) | Speed-up |
|---:|---:|---:|---:|
| 256 | 264.3 | 134.5 | 1.97x |
| 1024 | 2 872.8 | 547.4 | 5.25x |
| 4096 | 49 723.5 | 2 456.8 | 20.24x |

### `VirialEnergy` `observe!` latency (us/call)

| $N$ | Pre-PR $O(N^2 M)$ loop (us) | `CellList` $O(N M)$ (us) | Speed-up |
|---:|---:|---:|---:|
| 256 | 1 244.9 | 722.4 | 1.72x |
| 1024 | 18 383.2 | 3 718.3 | 4.94x |
| 4096 | 287 380.0 | 18 298.4 | 15.71x |

## Decision

1. **$O(1)$ inverse permutation (`prev::Vector{Int}` on `System`):**
   - `System` stores `prev::Vector{Int}` alongside `next::Vector{Int}` with invariant `s.prev[s.next[p]] == p` for all $p \in 1:N$, maintained in $O(1)$ in `exchange_tails!`, `insert_worldline!`, `relabel_last!`, `splice_worldline!`, and `excise_worldline!`, and verified in `check_invariants`.
   - `predecessor(s, p)` reads `s.prev[p]` in $O(1)$. This is required for `Swap` when $j + m > M$ (where the anchor bead $\alpha_k$ lies on particle $q = \text{next}[k]$, so a cell-list hit on $q$ maps back to candidate $k = \text{prev}[q]$ in $O(1)$) and also removes the $O(N)$ scan from `recede_worm!` and `recede_worldline!`.

2. **$O(1)$ `CellList`-guided `Swap` partner selection with exact detailed balance:**
   - Define a static cutoff radius $R_{\text{swap}} = 6 \sqrt{2 \lambda m \tau}$ (at $6\sigma$, $\exp(-R_{\text{swap}}^2 / (4 \lambda m \tau)) = e^{-18} \approx 1.5 \times 10^{-8}$).
   - Activate the cutoff via the static predicate `swap_uses_cutoff(s, R_swap)`: `cells_active(s)` holds and the minimum static cell neighborhood satisfies $2 k_{\min} + 1 < \text{ncells}$ and $4 (2 k_{\min} + 1)^d \le \text{ncells}^d$, where $k_{\min} = \lfloor R_{\text{swap}} \cdot \text{inv\_cell} \rfloor + 1$. Because this predicate depends only on static system and move parameters (never on bead positions or `max_radius`), forward state $X$ and reverse state $X'$ always agree on the candidate set definition.
   - When active, define the candidate set around the worm head $(p, j)$ at $x_h$:
     $$
     C_X = \{ k \in \{1, \dots, N\} \setminus \{p\} : d_{\text{torus}}(x_h, \alpha_k) \le R_{\text{swap}} \},
     $$
     where $\alpha_k = \text{chain\_end}(s, k, j + m)$. `collect_swap_candidates!` visits the $(2 k + 1)^d$ neighbor cells with conservative reach $k = \lfloor (R_{\text{swap}}(1 + 10^{-9}) + \text{max\_radius}) \cdot \text{inv\_cell}(1 + 10^{-9}) \rfloor + 1$ (falling back to a filtered $O(N)$ scan yielding the exact same set $C_X$ if a large `max_radius` exceeds 25% of the grid).
   - Sample $d \in C_X$ with probability $\rho_0(x_h, \alpha_d; t) / \Sigma_X$, where $\Sigma_X = \sum_{k \in C_X} \rho_0(x_h, \alpha_k; t)$ (rejecting if $C_X = \emptyset$).
   - **Reverse-membership check:** In the proposed state $X'$, the new head is $d$ at $x_\delta$ and the old head $p$ ends at $\alpha'_p = \alpha_d$, so $p \in C_{X'}$ if and only if $d_{\text{torus}}(x_\delta, \alpha_d) \le R_{\text{swap}}$. Reject immediately whenever $d_{\text{torus}}(x_\delta, \alpha_d) > R_{\text{swap}}$. Then forward and reverse transition supports are identical: both vanish if either $d_{\text{torus}}(x_h, \alpha_d) > R_{\text{swap}}$ or $d_{\text{torus}}(x_\delta, \alpha_d) > R_{\text{swap}}$, and otherwise the acceptance ratio is
     $$
     A(X \to X') = \min\!\left(1,\; \frac{\Sigma_X}{\Sigma'_{X'}} \exp\!\left(-\tau \Delta \sum V + \Delta \sum \ln \rho_{\text{pair}}\right)\right),
     $$
     with $\Sigma'_{X'} = \sum_{k \in C_{X'}} \rho_0(x_\delta, \alpha'_k; t)$ computed by placing $p$ at slot 1 and collecting all $k \notin \{d, p\}$ within $R_{\text{swap}}$ of $x_\delta$.

3. **$O(N)$ `CellList`-accelerated energy observables:**
   - When `cells_active(s)` holds, `thermodynamic_energy`, `virial_energy`, and `slice_force_scaling` query `mark_within!(s, view(s.r, :, jc, p), s.radius[p])` for each $p \in 1:(N - 1)$ and iterate only over $q \in \text{near}$ with $q > p$.
   - Because `mark_within!` returns the exact ascending list of particles passing `!apart(s, p, q, 0.0)`, `thermodynamic_energy` is bit-identical to the $O(N^2)$ loop, and `virial_energy` / `slice_force_scaling` skip only pairs whose pair virial or pair Hessian is identically zero.

## Not adopted

- **Truncating `PairDistance` to `rmax` via `CellList`:** `PairDistance` accumulates both the radial histogram below `rmax` and the global mean-square pair distance `estimate(g)` over all $N(N - 1)/2$ pairs. Skipping pairs beyond `rmax` would silently break `estimate(g)`.
- **Defining `Swap` candidates by cell membership rather than Euclidean torus distance:** A cell-based candidate set is sensitive to cell-boundary alignment and `max_radius` fluctuations between $X$ and $X'$. Filtering cell hits by the exact static distance bound $d_{\text{torus}}(\cdot, \alpha_k) \le R_{\text{swap}}$ makes $C_X$ geometry-only and independent of `max_radius`.

## Consequences

- `Swap` scales as $O(1)$ per attempt at fixed density (199x faster at $N = 4096$, flat at ~3 us/move) while preserving exact detailed balance, verified against exact finite-$M$ trapped-boson energy and cycle-length distributions with `Swap` dominating the chain.
- `ThermodynamicEnergy` and `VirialEnergy` scale as $O(N M)$ for finite-range interactions (20x and 16x faster at $N = 4096$) with zero allocations after warm-up.
- All existing small-$N$ golden workloads remain bit-identical because `swap_uses_cutoff` is false when the static $6\sigma$ neighborhood exceeds 25% of the cell grid.
