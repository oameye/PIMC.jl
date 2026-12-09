# 0074: Noncompact pair actions keep the all-particle scan

Status: accepted

## Context

ADR 0043 and issue #46 concern finite-range pair actions. They were solved with move-specific
near lists, which prune only pairs whose action is exactly zero; the proposed cell list was
measured and not adopted. Issue #145 separately identifies Lieb-Liniger and one-dimensional
hard-core interactions, whose pair actions have no finite range. In the current interface,
`interaction_range(U) = Inf` makes the near list contain every particle, so a moved link still
checks every other worldline.

For finite `g` and `τ`, the relative heat kernel of `LiebLinigerInteraction` has a nonzero
contact-scattering correction at every finite pair separation. The hard-rod image kernel also
has a nonzero correction for every pair of positive endpoint gaps. The one-dimensional
hard-core table has the same noncompact link tail. These terms can be small, but omitting a
nonzero term changes the pair-product action and the finite-M distribution.

## Decision

Keep the all-particle scan for these interactions. A neighbor structure may omit a pair only
when its pair action and derivative are exactly zero for every link state represented by the
structure. None of these current pair actions supplies such a finite cutoff or a proof that
non-neighbor pair terms cancel.

Treat an exact subquadratic evaluation of the existing pair sum as a separate algorithmic
problem. Any proposed method must preserve the same pair-action sum for every trial and cached
configuration, with detailed balance and an exact finite-M stationarity reference. If the
proposal instead truncates the pair product, it changes the sampled model and requires a new
action, derivation and reference.

## Considered and not adopted

- **Reuse ADR 0043's finite-range near list with a radius cutoff.** No finite radius bounds the
  nonzero link action, including links whose endpoints have very different separations. A
  radius would silently alter acceptance ratios.
- **Keep only adjacent particles in one-dimensional order.** The current weight is a product
  over all particle pairs. Non-adjacent pair factors are nonzero, and the ordering can change
  across a link or a permutation. Adjacency therefore does not prove a skipped factor is zero.
- **Maintain a per-slice cell or neighbor list.** A per-slice position list cannot bound a
  link action from one endpoint alone, while a union that preserves every potentially
  nonzero pair remains the all-pair set. It would add position-update and cache-invalidation
  state without reducing the exact pair sum.
- **Use a tail tolerance.** A tolerance defines a different action unless the omitted sum is
  restored exactly in the acceptance. No exact tail-summation method or finite-M reference for
  such a method is available.

## Consequences

- Lieb-Liniger and one-dimensional hard-core systems retain quadratic pair work when the
  number of particles grows; this item remains open as a performance limitation.
- Issue #46 remains closed: it covers finite-range pruning and its cell-list measurements,
  not these noncompact pair actions.
- A future proposal must state whether it accelerates the existing exact finite-M weight or
  defines a new truncated action, and provide the corresponding correctness argument before
  implementation.
