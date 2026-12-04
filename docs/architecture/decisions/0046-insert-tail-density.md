# 0046: Insert draws the tail from a density that the potential type chooses

Status: accepted. Amends 0030, whose Insert drew the tail uniformly in the box.

## Context

Insert (0030, docs/derivations.md §12.8) drew the tail of the new worldline uniformly in the
box, so its acceptance carried L^d and the potential factor e^{-τΣV}. For a small trapped
cloud in a large box most tails land where V is large: the insert is rejected, and since the
acceptances of Insert and Remove are inverse, the remove acceptance is low as well. N then
mixes slowly. Any density q of the tail that is positive on the box and exact to sample and to
evaluate keeps detailed balance, with 1/q(x) in place of L^d, provided Remove evaluates the
same q at the tail it deletes.

Measured on ideal bosons in the unit trap, β = 1, M = 10, `OpenClose(5; weight = 4)` with
`AdvanceRecede`, `Swap`, `Reshape`, `Displace`, 10⁶ (two dimensions) or 4·10⁶ (three) measured
steps after 5·10⁴ thermalisation steps, four seeds each, ranges over the seeds:

| system | tail | insert acceptance | remove acceptance | τ_int(N), steps | 1/(error² × time) of ⟨N⟩ |
|---|---|---|---|---|---|
| d = 2, L = 40, μ = 0, ⟨N⟩ = 1.19 | uniform | 0.030 to 0.031 | 0.028 to 0.034 | 910 to 1810 | 820 to 1820 |
| | Gaussian | 0.645 to 0.652 | 0.575 to 0.581 | 128 to 158 | 9200 to 11800 |
| d = 3, L = 20, μ = 0.5, ⟨N⟩ = 1.76 | uniform | 0.036 to 0.039 | 0.032 to 0.038 | 1320 to 1670 | 580 to 900 |
| | Gaussian | 0.609 to 0.611 | 0.515 to 0.519 | 170 to 220 | 5900 to 8200 |
| d = 2, L = 10, μ = -0.3, ⟨N⟩ = 0.81 | uniform | 0.273 to 0.274 | 0.244 to 0.248 | 129 to 152 | 24000 to 33000 |
| | Gaussian | 0.685 to 0.688 | 0.612 to 0.617 | 61 to 94 | 31000 to 52000 |

The benchmark `Efficiency / Particle number to 1 % / trap, small cloud, d = 2, L = 40`, the
first system brought to a 1 % error of ⟨N⟩ on three seeds, takes 9.5 s with the uniform tail
and 1.5 s with the Gaussian, 6.4 times less. The cost of a step does not change measurably:
the Gaussian tail costs one normal draw per coordinate and a few elementary functions per
insert or remove (0 bytes allocated, as before). The gain grows with the volume of the box
against that of the cloud; it is about 1.7 where the box is only a few clouds wide (L = 10).

### A repulsive cloud of many particles

The Gaussian is the cloud of one particle, and a repulsive cloud of many particles is wider,
so its edge, where inserts are accepted most easily, is proposed less often than it is
occupied. That was measured on `ContactInteraction(2.0; rmax = 3.0)`, the strongest coupling
inside its validity range, in the unit trap, d = 2, β = 1, M = 10, L = 16, capacity 64 or 80,
with the move set above. Each chain thermalised 10⁵ steps with the one-particle tail, then
10⁵ more while the per-coordinate rms of the beads was recorded, then the tail under test was
fixed, 5·10⁴ steps run, and 2·10⁷ steps measured. τ_int is in steps, from the blocked error
of each chain; the cost of a step is the same for every width, so τ_int is the cost at
fixed error. Four seeds each, ranges over the seeds:

| system | tail σ | insert acceptance | remove acceptance | τ_int(N) | τ_int(E) |
|---|---|---|---|---|---|
| μ = 4, ⟨N⟩ = 19.9, rms 1.26 to 1.28 | one particle, 1.04 | 0.081 | 0.90 | 2270 to 3390 | 1140 to 1740 |
| | measured rms | 0.088 to 0.110 | 0.98 to 0.99 | 3200 to 4110 | 1370 to 1890 |
| | 1.25 × rms | 0.089 to 0.091 | 1.00 | 2550 to 3130 | 1280 to 1570 |
| | 1.5 × rms | 0.089 to 0.090 | 1.00 | 2810 to 3700 | 1410 to 1870 |
| | 2 × rms | 0.088 to 0.089 | 0.98 | 2700 to 3850 | 1290 to 2140 |
| | uniform | 0.060 to 0.061 | 0.67 to 0.68 | 3210 to 5280 | 1720 to 2350 |
| μ = 6, ⟨N⟩ = 42.9, rms 1.48 to 1.52 | one particle, 1.04 | 0.030 to 0.037 | 0.82 to 0.85 | 7270 to 11000 | 4470 to 6980 |
| | measured rms | 0.035 to 0.044 | 1.00 | 7250 to 11500 | 4390 to 7350 |
| | 1.25 × rms | 0.035 to 0.044 | 1.00 | 8640 to 9790 | 5420 to 6360 |
| | 1.5 × rms | 0.035 to 0.044 | 1.00 | 7970 to 9820 | 4240 to 5360 |
| | 2 × rms | 0.035 to 0.044 | 0.98 to 0.99 | 8130 to 10700 | 5360 to 6280 |
| | uniform | 0.030 to 0.036 | 0.82 to 0.86 | 8230 to 10100 | 5120 to 6380 |

No width does better than the one-particle Gaussian beyond the spread of the seeds, in ⟨N⟩ or
in the energy, and at ⟨N⟩ = 43 not even the uniform tail does worse. A wider tail lifts the
remove acceptance to about 1 and the insert acceptance by about a tenth, but the insert stays
below 0.11 for every q, and at ⟨N⟩ = 43 it varies more between seeds than between tails. The
tail density moves only the factor e^{-τΣV}/q(x) of the insert; the pair action of the new
worldline, a free walk through the paths already in the cloud, is the same for every q, and
in a repulsive cloud the potential and the repulsion together are nearly flat across it (in
the Thomas-Fermi picture V + g n is constant there), so where in the cloud the tail lands
matters little.

`HarmonicInteraction` with κ < 0, the other repulsive interaction, gives no such cloud: the
relative modes soften as k + Nκ falls with N, Z_N grows with N, and the chain runs to the
capacity. At κ = -0.02, capacity 40, ⟨N⟩ was 0.7 at μ = -0.5 and 39.8 to 40.0 at μ ≥ 1.

## Decision

- **The tail density is a type chosen from the potential type**, `tail_density(V, s)`:
  `UniformTail` by default, `GaussianTail(σ)` for `HarmonicTrap`. The choice is resolved at
  compile time by dispatch; there is no runtime switch and no new keyword.
- **The Gaussian is that of the one-particle thermal cloud** (`cloud_size`), centred on the
  origin of the trap and wrapped into the box, with σ at most L. Wrapping a normal draw gives
  the image-summed Gaussian exactly, and the image sum is evaluated exactly, so nothing is
  truncated or redrawn and no correction enters the acceptance. The cap at L keeps the image
  sum within its 64 box lengths; a trap with k ≤ 0 has an infinite cloud and gets σ = L,
  which is uniform to about 10⁻⁸.
- **q depends on the tail position only**, not on the configuration, so Remove evaluates it
  from the stored tail with no reconstruction.
- The uniform tail draws exactly the random numbers it drew before and its acceptance is
  bitwise the same, so only grand-canonical chains in a `HarmonicTrap` change their draw
  order. Of the golden files, `grand_canonical_N2_M10` alone is re-recorded.

## Not adopted

- **A tail drawn near the existing beads**, q(x) = ε L^{-d} + (1 - ε)(NM)^{-1} Σ_b K(x - r_b)
  with a kernel K of about the thermal length. Its density is a sum over all N M beads of the
  configuration, evaluated at every insert and, on the configuration without the worldline,
  at every remove, against the O(M) work of the rest of the move. It needs the uniform part
  for the empty system, so the transitions between N = 0 and 1, frequent at ⟨N⟩ ≈ 1.2 where
  P(0) = 0.35, keep the uniform acceptance. Not measured: the Gaussian already
  accepts 61 to 69 % of the inserts in the trapped cases above, so no proposal can raise the
  insert acceptance by more than a factor 1.6 there, and that ceiling does not pay for an
  O(NM) density and a configuration-dependent reverse probability.
- **A tail density ∝ e^{-τMV}, truncated**, for any potential. It is the classical density,
  exact to evaluate only with its normalisation, which for a general potential needs a
  numerical integral over the box, and exact to sample only by rejection. The harmonic trap
  has it in closed form, which is the Gaussian adopted (at high temperature the two agree).
- **A width from `cloud_size` for every potential with a finite cloud**, without a method per
  type. It is a runtime decision, `isfinite(cloud_size(V, λ, β))`, between two densities, and
  `cloud_size` states only the second moment of the cloud, not that it is Gaussian; a
  potential whose cloud has heavier tails would be undersampled where the inserts that remove
  the most worldlines lie. Where the cloud is Gaussian the type says so with a method.
- **A tail width set from the cloud measured during thermalisation**, frozen for the
  measurement, or a Thomas-Fermi profile of the measured radius. Both are exact while frozen,
  but the measurement above shows nothing to gain: widths from 1 to 2 times the measured
  rms of a contact-interacting cloud of 20 or 43 particles give the same τ_int(N) and τ_int(E)
  as the one-particle Gaussian within the spread of four seeds. A tuned width would add state
  to `OpenClose` and a second tuning rule for no measured gain.
- **A public `tail_density` for user potentials.** It would be the first extension point of a
  move rather than of the physics; it stays internal until a potential other than the trap
  asks for it.
- **The uniform draw for every potential (the status quo).** It takes 6.4 times as long to a
  fixed error of ⟨N⟩ in the target case.

## Consequences

- A `HarmonicTrap` grand-canonical chain differs from what it was before this change; the
  physics it samples does not.
- `test/moves/detailed_balance_grand_canonical.jl` covers the small cloud in a large box
  (⟨N⟩, κ_T, ⟨E⟩ and P(N) by Hotelling's test over 40 replicas), the fallback (free bosons on
  a ring, now also with P(N)) and the flat trap k = 0, where q is the Gaussian of width L and
  only its image sum makes it uniform.
- The Gaussian is the cloud of one particle. A repulsive cloud of many particles is wider,
  and its edge is proposed less often than it is occupied, but that does not slow the chain
  there: in the contact-interacting clouds of ⟨N⟩ = 20 and 43 above, no tail width and not
  the uniform tail beats it at fixed error of ⟨N⟩ or the energy. Insert in a dense cloud is
  limited by the pair action of the new worldline, which no tail density changes.
