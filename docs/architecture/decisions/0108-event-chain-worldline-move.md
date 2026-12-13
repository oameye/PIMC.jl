# 0108: Rejection-free lifted Event-Chain worldline move (`EventChainDisplace`)

Status: accepted

Follows ADR 0096 (`CellList` and sparse pairs), ADR 0104 (`CutoffMode.ShiftedForce` for `PrimitivePairInteraction`), and ADR 0106 (`MultiTryDisplace`) for `#144`.

## Context

In dense continuous-space quantum fluids (2D/3D hard spheres and disks, 2D Bose gases, and 3D liquid $^4\text{He}$), standard diffusive centre-of-mass displacements (`Displace`) suffer from small tuned step sizes and diffusive $O(L^2)$ relaxation of long-wavelength density and pair-distance modes. Non-reversible lifted Event-Chain Monte Carlo (ECMC; Michel, Kapfer and Krauth, J. Chem. Phys. 140, 054116 (2014); Krauth, Front. Phys. 9, 663457 (2021)) replaces diffusive proposals with ballistic, rejection-free chains of colliding particles, satisfying exact global balance without detailed balance and reducing autocorrelation times in dense fluids.

Adapting ECMC to continuous-space bosonic PIMC introduces three design requirements:

1. **Kinetic invariance and bosonic permutation cycles:** Moving a single particle that belongs to a multi-particle exchange cycle stretches its inter-particle link at slice $M$. Moving an entire permutation cycle $C$ rigidly keeps all kinetic spring terms and intra-cycle pair separations strictly invariant.
2. **Stationary lifting distribution over cycles:** When lifting transfers from active cycle $C_a$ to colliding partner cycle $C_b$, the inter-cycle pair rate sum $\sum_{p \in C_a, q \in C_b} \lambda_{p \to q}$ is symmetric in the cycle identities, so the stationary lifted distribution is uniform over the $N_c$ permutation cycles ($\pi(R, P)/N_c$), not uniform over the $N$ particles.
3. **Exact event sampling without discretization error:** PIMC.jl supports both smooth/monotone bead-term potentials (`HarmonicInteraction`, `PrimitivePairInteraction` with `AzizPotential` under `CutoffMode.ShiftedForce` and `CutoffMode.Hard`) and tabulated exact two-body propagators (`PairPotentialPropagator` for `HardCorePotential` and `AzizPotential`, `ContactPropagator`, `HardRodInteraction`) that combine hard cores, logarithmic wall divergences (`wall_log_weight`), and finite-range table cutoffs.

## Decision

1. **Public API (`EventChainDisplace`):**
   - Export `EventChainDisplace(chain_length; weight = 1.0)` as a concrete `AbstractMove` with fields `(chain_length::Float64, weight::Float64, stats::S)` (zero `Union` types, concrete fields, no acceptance-rate tuning since acceptance is identically 1).
   - Compatible with `System`, `Replicas`, `Chains` (`KernelEx(HostLoop())`), `write_state` / `read_state!` (`MOVE_EVENT_CHAIN_DISPLACE = UInt8(8)`), `cache_pairs = true/false`, and `CellList`.
   - Applies in `Sector.Z` (`is_applicable(::EventChainDisplace, sec) = (sec == Sector.Z)`). Boundary validation (`check_move` in `check_thermalise` and `check_measure`) enforces `NoPotential()`, `Primitive()`, and a supported interaction (`NoInteraction`, `HarmonicInteraction`, `HardRodInteraction`, `PrimitivePairInteraction{AzizPotential}`, `PairPotentialPropagator`, `ContactPropagator`, and `ScaledInteraction` wrapping any of these), throwing `ArgumentError` otherwise.
2. **Uniform cycle lifting and exact global balance (`docs/derivations.md` §27):**
   - Each call enumerates the $N_c$ permutation cycles of `s.next` in $O(N)$ using `s.work.incycle` and `s.work.cycle` (zero allocations) and selects the starting cycle uniformly with probability $1/N_c$, along with a uniformly random axis $\alpha \in \{1,\dots,d\}$ and direction $\sigma \in \{-1, +1\}$.
   - Each ray segment is capped at $s_{\text{cap}} = \min(\ell_{\text{rem}}, L/2)$, which is exact by memorylessness of the inhomogeneous Poisson event process and guarantees each bead's minimum-image coordinate wraps across $\pm L/2$ at most once.
   - Inter-cycle pair factors use exact factorised Metropolis event rates $\lambda_{pq,j}(s) = \max(0, \partial_s E_{pq,j}(s))$:
     - `HarmonicInteraction` and `HardRodInteraction`: exact closed-form analytic inversion.
     - `PrimitivePairInteraction{AzizPotential}`: exact piecewise-monotone decomposition around the unique radial minimum $r_{\min}$ with safeguarded Newton-bisection inversion to machine precision and exact step-jump accounting at $r_{\max}$ for `CutoffMode.Hard`.
     - `PairPotentialPropagator` and `ContactPropagator`: exact active-range interval intersection, exact hard-core collision bounds, exact entry/exit step-jump accounting, exact analytical ray derivatives of the cubic/bilinear tables and `wall_log_weight`, and Lewis-Shedler thinning using rigorous local directional derivative bounds.
3. **`CellList` slab traversal:**
   - When `cells_active(s)` holds, partner search sweeps cell slabs along $\sigma e_\alpha$ within the transverse interaction tube and terminates early as soon as the next slab's minimum longitudinal approach distance exceeds the current earliest event $s^*$.
   - Advancing a cycle updates `s.r`, `s.radius`, `s.cells` (via `refresh_bounds!`), and `s.pairs` (when `pair_cached(s)` is true), maintaining all `System` invariants after every segment.

## Alternatives not adopted

- **External potential reflections (`HarmonicTrap`, `OpticalLattice`):** An external potential factor cannot transfer lifting to another particle and requires either direction reversal or resampling with a separate balance proof. Restricting `EventChainDisplace` to translation-invariant bulk fluids (`NoPotential()`) keeps the global-balance proof simple, airtight, and focused on the dense bulk systems where ECMC excels.
- **Uniform particle selection for multi-particle cycles:** Picking a starting particle uniformly among $N$ weights each cycle $C$ by $|C|/N$, which violates global balance when cycles of different lengths collide unless rates are reweighted by cycle sizes. Uniform cycle selection ($1/N_c$) preserves exact global balance with unmodified pair rates and is verified in the superfluid phase with active bosonic permutations (`PermutationCycles`, `WindingSuperfluidFraction`).
- **Fixed-step discretization of tabulated pair actions:** Discretizing the ray into small steps introduces $O(\delta)$ global-balance bias and misses sharp features near hard cores. Exact local-bound Lewis-Shedler thinning has zero discretization error.

## Consequences

- Dense-fluid autocorrelation times drop substantially: on dense 2D hard disks ($N = 16$, $a = 1.0$, $L = 6.0$), `EventChainDisplace` cuts the `PairDistance` integrated autocorrelation time by 6.8x relative to `Displace`; on dense 3D liquid $^4\text{He}$ ($N = 32$, $\rho = 0.0218\text{ \AA}^{-3}$, `CutoffMode.ShiftedForce`), it cuts `PairDistance` and `CentroidVirialEnergy` autocorrelation times by 4.3x and 6.5x respectively.
- All supported interactions pass exact finite-$M$ stationarity checks against `Displace` (including strong bosonic exchange cycles and `CentroidVirialEnergy`), `check_invariants`, `state_io` round-trip, `Chains(HostLoop())`, and JET inference checks.
