# 0101: Interaction-strength and generalised parameter replica exchange

Status: accepted

## Context

In continuous-space bosonic PIMC, strong repulsive pair interactions (such as helium under the
Aziz potential, hard cores, or strong 1D/2D contact couplings) and deep optical lattices
suppress worldline permutations and winding-number fluctuations even at fixed temperature and
chemical potential. Zhao and Todo (Phys. Rev. E 113, 065304 (2026), arXiv:2602.05500) showed
that replica exchange along an interaction-strength ladder at fixed β, M and L, connecting the
target interacting system to the non-interacting ideal Bose gas where permutation cycles and
winding numbers mix freely, dramatically reduces autocorrelation times for global permutation
observables (#144 item 5).

ADR 0089 established `Tempering{S, M}` with the deterministic even-odd (DEO) non-reversible
schedule on a homogeneous `Vector{S}` of concrete `System` instances. That already handles
direct parameter ladders where the interaction or potential struct carries a coupling that can
be varied across rungs (such as `HarmonicInteraction(κ)`, `HarmonicTrap(k)` or
`OpticalLattice(depth, angles)`). However, three gaps remained for general interaction-strength
replica exchange:

1. Parameter-free pair potentials (`AzizPotential`) and strictly positive-coupling propagators
   (`ContactInteraction`, `LiebLinigerInteraction`, `InverseSquareInteraction`,
   `HardRodInteraction`) had no way to reach the non-interacting ideal Bose gas (`scale = 0`)
   within the same concrete `System` type as the interacting target (`scale = 1`).
2. Proposing a swap between two adjacent interaction-strength rungs sharing one prepared pair
   propagator evaluated `pair_action` across all O(N² M) pair links on every attempt, even when
   the scaled pair sums were already cached.
3. On an accepted swap at fixed β, M and L, `swap_configurations!` refreshed every cache
   (`pot`, `radius`, `pairs`) unconditionally, even those whose parameters did not differ, and
   evaluated `link_action(s, p, q, j)` twice per unordered pair `(p, q)`.

## Decision

**`ScaledInteraction{U <: AbstractInteraction}` bridges any interaction from ideal gas to full
strength within one concrete `System` type.** `ScaledInteraction(interaction, scale)` holds a
concrete `interaction::U` and a finite `scale >= 0` (`Float64`). Preparing it prepares `U`
(preserving identity `===` when already prepared), so a ladder `0 = α₁ < α₂ < ... < α_K = 1`
built from one prepared propagator (`ContactPropagator`, `PairPotentialPropagator`,
`InverseSquarePropagator`) shares its immutable table across all K rungs without rebuilding it.
At `scale = 0`, `pair_action`, `pair_action_derivative`, `pair_gradient`, `pair_hessian`,
`pair_virial`, `pair_action_virial` and `core_radius` all return `0.0` (avoiding `0 * (-Inf)`
on hard cores), so that rung samples the exact ideal Bose gas while keeping the same concrete
`System` type and pair-cache layout as every interacting rung. At `scale = 1`, it reproduces
`U` exactly.

**Exact fixed-β swap acceptance with a cached-sum fast path for shared-base
`ScaledInteraction`.** At fixed β and M (same τ), the free-particle kinetic action and
propagator normalisation cancel identically, leaving
`ln A = -[(U_a(X_b) + U_b(X_a)) - (U_a(X_a) + U_b(X_b))]` across `Primitive`, uncoupled
`TakahashiImada`, coupled `TakahashiImada` (including total-force terms), and all pair-product
propagators. When both adjacent replicas wrap the same base interaction in `ScaledInteraction`
at the same τ:

- If `α_a > 0` and `α_b > 0`, neither configuration can violate the shared hard core, and
  `pair_action_swap_delta` computes
  `(α_a / α_b - 1) * cached_pair_action_sum(s_b) + (α_b / α_a - 1) * cached_pair_action_sum(s_a)`
  directly from cached pair sums without calling `pair_action`.
- If one rung has `α = 0`, its own cross pair sum is identically `0.0` and is skipped, while
  the interacting rung's cross pair sum is evaluated on the ideal-gas configuration so any
  hard-core overlap returns `-Inf` and rejects the swap.

**Per-cache swap/refresh separation and symmetric pair refresh.** On an accepted swap,
`swap_configurations!` swaps `pot` in place whenever `τ` and `potential` match, swaps `radius`
in place whenever both replicas prune (since worldline bounds depend only on `r` and `L`), and
swaps `pairs` in place whenever `τ` and `interaction` match (such as on an optical-lattice
depth or trap-stiffness ladder). When `pairs` must be refreshed, `refresh_pairs!` fills
`s.pairs` with `0.0` for `ScaledInteraction` at `scale = 0`, and otherwise loops over `p < q`
and writes `link_action(s, p, q, j)` symmetrically to both `[q, p, j]` and `[p, q, j]`,
halving pair-action evaluations while keeping exact `===` bit-identity for `check_invariants`.

## Not adopted

- **Heterogeneous replica containers (`Vector{System}` or `Tuple` of distinct `System` types).**
  `Vector{System}` boxes every hot-path call and fails JET inference and `--trim=safe`. A
  heterogeneous `Tuple` would compile a distinct type per ladder length K, violating the rule
  that problem sizes stay runtime data. `ScaledInteraction` keeps every rung in one concrete
  `Vector{S}`.
- **A separate `ScaledPairPotential` wrapper for matrix squaring.** Scaling `V(r)` before
  matrix squaring requires rebuilding K separate propagator tables at setup and covers only
  `AbstractPairPotential`, leaving `ContactInteraction`, `LiebLinigerInteraction`,
  `InverseSquareInteraction` and `HardRodInteraction` uncovered. `ScaledInteraction` handles
  every `AbstractInteraction` uniformly and shares one prepared table across all rungs.
- **In-place rescaling of `s.pairs` by `α_a / α_b` on accepted swaps.** Floating-point
  multiplication `(α_a / α_b) * (α_b * u)` can differ from `α_a * u` by 1 ULP, violating the
  exact `===` check in `check_invariants`. Recomputing `s.pairs` symmetrically on accepted
  swaps preserves exact invariants and runs only on accepted swaps.

## Consequences

- `ScaledInteraction` is exported and added to the shared `INTERACTIONS` workload corpus, so
  `test/system/interface.jl`, `test/quality/allocations.jl`, `test/quality/concrete_types.jl`,
  `test/quality/aqua.jl` and `test/quality/inference.jl` cover it automatically.
- `Tempering` remains a single unified driver across μ, β, potential-depth and
  interaction-strength ladders with the DEO schedule (`swap_rates`, `round_trips`), bit-identical
  between `SerialEx` and `ThreadedEx`.
- Derivations are recorded in `docs/derivations.md` §21, and exact finite-M stationarity is
  validated in `test/system/tempering.jl`.
