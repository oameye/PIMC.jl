# Derivations

This note derives every formula the sampler relies on: the target distribution, the
acceptance probability of each move, the energy estimators and the contact propagator's τ
derivative. It starts from the thesis (arXiv:2406.03959, Ch. 4) and states where the code
departs from it. Every result names the test that validates it numerically.

## 1. Target distribution

The box is the torus [-L, L)^d. There are N particles with M beads each, τ = β/M and
λ = ħ²/2m. A configuration X = (r, P) holds the bead positions r_{p,j} and the permutation
P, stored as `next`. The link leaving bead (p, j) ends at its successor s(p, j): bead
(p, j+1) for j < M, and bead (next[p], 1) for j = M.

The sampled weight is the discretised density matrix in the pair-product form (thesis,
sections "Path Integral Monte Carlo" and "Small-time propagator"):

    π(X) ∝ Π_{p,j} ρ₀(r_{p,j}, r_{s(p,j)}; τ) · Π_{p,j} exp(-τ V(r_{p,j})) · Π_{j} Π_{p<q} exp(u_{pq,j})

where

    ρ₀(x, y; t) = (4πλt)^{-d/2} exp(-|x - y|²/(4λt))

is the free propagator with |·| the minimum-image distance, and

    u_{pq,j} = pair_action(U, |r|², |r′|², |r - r′|², τ, λ)

is ln(ρ_rel/ρ₀_rel) for the relative displacements r and r′ of the pair's link on slice j.

For bosons every permutation has weight +1, so P is sampled as a variable. Distinguishable
particles are sampled by leaving out `Swap`, which keeps P the identity.

**Minimum image.** The exact propagator on the torus (side 2L) is a sum over images. π keeps
only the nearest one. For a link displacement Δ in one coordinate, the next image lies at
2L - |Δ| and carries the relative weight exp(-L(L - |Δ|)/(λτ)), which is about exp(-L²/(λτ))
for a typical link (|Δ| of order √(λτ) ≪ L). This defines the target, not an error of the
moves.

Every move below is exact for this π under one condition: each proposed link displacement
stays below L in every coordinate, so that its unwrapped and minimum-image displacements
agree. A Gaussian link of variance 2λτ violates it with probability erfc(L/(2√(λτ))) per
coordinate. In the test suite the smallest margin is the hard-core test of
`test/moves/moves.jl` (L = 1.5, λτ = 0.025), where the probability is 2·10⁻¹¹ per link
coordinate. The workloads lie between 10⁻¹⁵ (`free_N4_M16`) and 10⁻⁸⁸
(`lattice_N16_M100`). A violating proposal is accepted with a slightly wrong ratio; it is
too rare to matter at these margins.

## 2. Metropolis–Hastings, the move mixture and tuning

A move proposes X → X′ with density T(X → X′) and accepts with

    A(X → X′) = min(1, π(X′) T(X′ → X) / (π(X) T(X → X′)))

as in the thesis, section "Markov Chain Monte Carlo"

which satisfies π(X) T(X → X′) A(X → X′) = π(X′) T(X′ → X) A(X′ → X).

When several proposal paths lead from X to the same X′ (as in `Swap`, §5), it is enough
that each path k is accepted with its own ratio π(X′) T_k̄(X′ → X)/(π(X) T_k(X → X′)),
where k̄ is the reverse path of k. Then detailed balance holds path by path, and so does
the sum over paths.

`run!` picks move i with probability wᵢ/Σw, independently of X (`select_and_step!`).
The kernel Σᵢ (wᵢ/Σw) Kᵢ is a mixture of kernels that each satisfy detailed balance with
respect to π, so it satisfies it too.

The move sizes (the `CenterOfMass` step and the `Reshape` window) adapt only inside
`thermalise!`. In `run!` they are fixed, so the measured chain is a homogeneous Markov chain
with the kernels below. `test/moves/moves.jl` checks that the sizes are frozen.

## 3. Free-particle bridge (`levy_bridge!`)

Given end points y₀ and y_m of m links, the free bridge density of the interior is

    B(y₁, …, y_{m-1} | y₀, y_m) = Π_{i=0}^{m-1} ρ₀(y_i, y_{i+1}; τ) / ρ₀(y₀, y_m; mτ)

It is normalised by the Chapman–Kolmogorov identity ∫ ρ₀(x, y; t) ρ₀(y, z; t′) dy =
ρ₀(x, z; t + t′).

The Lévy construction (thesis, section "Reshape update") samples this density one bead at
a time. With K
links left from y_{k-1} to y_m, so K = m - k + 1, the conditional of y_k is

    ρ₀(y_{k-1}, y_k; τ) ρ₀(y_k, y_m; (K-1)τ) / ρ₀(y_{k-1}, y_m; Kτ)

Its exponent in y_k is -|y_k - y_{k-1}|²/(4λτ) - |y_k - y_m|²/(4λ(K-1)τ). Completing the
square gives a Gaussian in each coordinate with

    precision  1/(2λτ) + 1/(2λ(K-1)τ) = K/(2λτ(K-1))  ⇒  variance 2λτ (K-1)/K
    mean       ((K-1) y_{k-1} + y_m)/K

This is the code's α = (K-1)/K, mean α y_{k-1} + (1-α) y_m and σ = √(2λτα). For a sampled
column i (point y_{i-1}), the code's `K = npoints - i + 1` equals m - (i-1) + 1 = K ✓.

The product of the conditionals telescopes: every ρ₀(y_k, y_m; (K-1)τ) cancels the
denominator of the next factor. What remains is B, so the construction samples B exactly.

The code first moves y_m to the minimum image of y₀, builds the bridge in unwrapped
coordinates and wraps afterwards. Under the assumption of §1 this is the same density.

The marginals of B follow from the Brownian bridge. Bead k has mean
y₀ + (k/m)(y_m - y₀), and two beads k ≤ l have covariance 2λτ k(m-l)/m per coordinate.

**Validated by** `test/moves/detailed_balance.jl` ("Lévy bridge samples the free bridge"),
which compares the sampled means and the full covariance matrix with these formulas.

## 4. `CenterOfMass`

**Proposal.**
1. Pick a particle uniformly, so its permutation cycle C is chosen with probability |C|/N.
2. Draw δ uniformly from [-Δ, Δ]^d with Δ ≤ L.
3. Translate every bead of C by δ, then wrap.

The reverse move picks a particle of the same cycle, with probability |C|/N because the
cycle structure is unchanged, and draws -δ with the same density (2Δ)^{-d}. With Δ ≤ L the
map from δ to a torus translation is one-to-one except on a set of measure zero. Hence
T(X → X′) = T(X′ → X).

**Weight ratio.**
- *Kinetic part.* Every link of a bead in C ends in C, because a cycle is closed under
  `next`. Translating both ends by the same δ leaves every minimum-image displacement
  unchanged, since wrap(x + δ) - wrap(y + δ) ≡ x - y mod 2L. So the kinetic factor is
  unchanged.
- *Pair part.* For the same reason, every pair link with both particles in C is unchanged.
  Only pairs with one particle in C and one outside change, and so do the potentials of
  the beads of C.

So

    A = min(1, exp(-τ Σ_{p∈C,j} ΔV(r_{p,j}) + Σ_{p∈C, q∉C, j} Δu_{pq,j}))

as in the thesis (section "Center-of-mass update") and the docstring.

**Validated by** `test/moves/detailed_balance.jl` ("CenterOfMass", with `CenterOfMass` at 90 %
weight on two particles with a harmonic pair interaction, against the exact finite-M energy
and ⟨r₁₂²⟩).

## 5. `Reshape`

**Proposal.**
1. Pick p₀ uniformly from 1..N, j₀ from 1..M and m from 2..m̄, where
   m̄ = clamp(slices, 2, M - 1).
2. The window holds the chain beads b_i = (p₀, j₀ + i) for i = 0..m, following `next`
   across slice M.
3. Resample the interior b_1..b_{m-1} from B(· | r_{b₀}, r_{b_m}) (§3), keeping the ends.

Because m ≤ M - 1, the m + 1 beads of the window lie on distinct slices. A pair link
therefore never joins two window beads, and no bead is counted twice.

The reverse move uses the same (p₀, j₀, m), since the permutation is unchanged, and
resamples the old interior. Both selection probabilities are 1/(N M (m̄ - 1)), so

    T(X → X′)/T(X′ → X) = Π ρ₀(new links)/Π ρ₀(old links)

because the normaliser ρ₀(r_{b₀}, r_{b_m}; mτ) is common to both. The ratio π(X′)/π(X)
contains the same kinetic ratio, which cancels. What remains is

    A = min(1, exp(-τ Σ_{interior} ΔV + Σ_{i, q ≠ p(b_i)} Δu))

as in the thesis (section "Reshape update").

The pair sum runs over the m window links against every other particle's link on the same
slice. The particle carrying a window link is skipped, because a particle has no pair link
with itself.

Other window choices could produce the same X′: a window whose interior includes all the
changed beads, with the extra beads resampled onto their old positions. That event has
probability zero, so the reverse path is unique almost surely.

**Validated by** `test/moves/detailed_balance.jl` ("Reshape", with `Reshape` alone, which is
ergodic for one particle, against the exact finite-M energy of the trapped particle).

## 6. `Swap`

**Proposal.**
1. Pick n₁ uniformly and j₀ uniformly. The window is m = clamp(slices, 2, M - 1) links,
   not random.
2. For every particle k, let x_k be bead (k, j₀) and E_k the bead m links further along k's
   chain (`chain_end`). Weight
   w(n₁, k) = ρ₀(x_{n₁}, E_k; mτ) ρ₀(x_k, E_{n₁}; mτ), and Σ(n₁; X) = Σ_k w(n₁, k).
3. Pick n₂ with probability w(n₁, n₂)/Σ(n₁; X). If n₂ = n₁, the attempt counts as rejected.
4. Regrow chain n₁'s interior as a bridge from x_{n₁} to E_{n₂}, and chain n₂'s interior
   from x_{n₂} to E_{n₁}.
5. Exchange the tails beyond the end beads (`exchange_tails!`), so that chain n₁ continues
   along n₂'s old tail and vice versa.

**Forward density** along the path (n₁ picks n₂):

    T = (1/N)(1/M) · w(n₁, n₂)/Σ(n₁; X)
        · Π_{A′} ρ₀ / ρ₀(x_{n₁}, E_{n₂}; mτ) · Π_{B′} ρ₀ / ρ₀(x_{n₂}, E_{n₁}; mτ)
      = Π_{A′∪B′} ρ₀ / (N M Σ(n₁; X))

The two bridge normalisers are exactly the factors of w(n₁, n₂), so they cancel. Dropping
the normalisation (4πλmτ)^{-d/2} from w, as the code does, multiplies every w by the same
constant and leaves w/Σ unchanged.

**Reverse path.** From X′ the reverse path is again n₁ picking n₂. The start beads x_k
are unchanged, and in X′ chains n₁ and n₂ end at E′_{n₁} = E_{n₂} and E′_{n₂} = E_{n₁}.
No other end bead changes: the bead E_k of a chain k ∉ {n₁, n₂} lies on slice j₀ + m, which
is outside both windows' interiors. Regrowing onto the old ends restores X, so

    T(X′ → X) = Π_{A∪B} ρ₀ / (N M Σ(n₁; X′))

**Acceptance.**

    A = min(1, Σ(n₁; X)/Σ(n₁; X′) · exp(-τ ΔΣV + ΔΣu))

The code evaluates Σ(n₁; X′) by substituting E_{n₂} for E_{n₁} and E_{n₁} for E_{n₂} in
the forward weights (the `Ek` line). The pair change includes the link of chain n₁ against
chain n₂, in which both ends move.

The other path, n₂ picking n₁, reaches the same X′. It is its own reverse path with its own
ratio Σ(n₂; X)/Σ(n₂; X′), so §2 covers it.

**Departure from the thesis.** The thesis (section "Permutation update") samples n₂ with
these weights but states the acceptance as min(1, e^{τΔS}), the same as `Reshape`. That
omits Σ(n₁; X)/Σ(n₁; X′). The factor is not one in general, because the end beads of n₁
and n₂ trade places. Without it the exchange probability is biased. The code includes it.

**Validated by** `test/moves/detailed_balance_swap.jl` (with `Swap` at 80 % weight on two
bosons in the trap, with and without a harmonic pair interaction, against the exact
finite-M exchange probability and energy).

## 7. Pair pruning is exact

A pair term is skipped only when the triangle inequality on the torus bounds the start of
every link of the pair beyond the interaction range R. Under the `interaction_range`
contract such a term is exactly zero (ADR 0004). The sums are therefore unchanged bit for
bit.

**Validated by** `test/moves/pruning.jl` (identical chains with and without pruning).

## 8. Thermodynamic energy (`Energy`)

The partition function at fixed M is Z = ∫ dX π(X). Its logarithm has the τ dependence

    ln π = -(dNM/2) ln(4πλτ) - Σ_links |Δ|²/(4λτ) - τ Σ_{p,j} V + Σ_{j,p<q} u(τ)

With E = -∂ ln Z/∂β and ∂/∂β = (1/M) ∂/∂τ at fixed M:

    E = ⟨ dN/(2τ) - Σ|Δ|²/(4λτ²M) + ΣV/M - Σ ∂_τ u / M ⟩

This is the docstring of `Energy` and `thermodynamic_energy`. `pair_action_derivative` is
∂_τ u at fixed positions.

For `HarmonicPair`, u = -τ(U(r) + U(r′))/2 with U = κr²/2, so ∂_τ u = -(κ/2)(rr + rr′)/2,
as in the code.

**Validated by** every scenario test (exact finite-M energies).

## 9. Virial energy (`VirialEnergy`)

Let S = -ln π with the primitive action, plus a primitive pair potential if there is one.
The kinetic part K = Σ|Δ|²/(4λτ) is homogeneous of degree 2 in the bead coordinates. Take
the identity

    Σ_{p,j} ∫ ∂/∂r_{p,j} · (r_{p,j} e^{-S}) dX = 0

It holds when the density vanishes at the box boundary, which needs a confining potential
(`confining`); this is why `VirialEnergy` requires one. It gives

    dNM = ⟨Σ r·∇S⟩ = ⟨2K⟩ + τ⟨Σ_{p,j} r·∇V⟩ + τ⟨Σ_{j,p<q} r_{pq}·∇U(r_{pq})⟩

using Euler's theorem for K and translation invariance of U, which turns
r_p·∇_p U + r_q·∇_q U into r_pq·∇U. Substituting ⟨Σ|Δ|²/(4λτ²M)⟩ = ⟨2K⟩/(2τM) into §8
cancels dN/(2τ) and gives

    E = ⟨ (1/M) Σ_{p,j} [V + r·∇V/2] + (1/M) Σ_{j,p<q} [U + r·∇U/2] ⟩

This is exact at finite M for the primitive action. Permutations do not change it, because
K stays homogeneous of degree 2 for any `next`. The derivation needs a primitive pair
potential, so `supports_virial` is false for the pair-product contact propagator.
`pair_virial(U, rr)` returns U + r·∇U/2; for κr²/2 that is κr².

**Validated by** the harmonic scenario tests (virial estimate against the exact energy) and
`test/system/interface.jl` (finite-difference `virial` and `pair_virial`).

## 10. Contact propagator derivative

The relative coordinate of two particles diffuses with constant 2λ, so

    ρ₀_rel(r, r′; τ) = exp(-dd/(4σ))/(4πσ),   σ = 2λτ, in two dimensions

With the tabulated scattering correction T(r, r′; σ), u = ln(1 + T/ρ₀_rel) = ln(1 + Tq),
where q = 4πσ exp(dd/(4σ)). Then

    dq/dσ = q (1/σ - dd/(4σ²))
    ∂_τ u = 2λ (∂_σT q + T dq/dσ)/(1 + Tq)

This is `pair_action_derivative(::ContactPropagator2D)`.

**Validated by** `test/system/interactions.jl` (finite difference across tables built for
τ ± ε) and the contact scenario tests.

## 11. Exact references

The scenario tests compare with the exact finite-M ring polymer: Gaussian normal modes with
periodic angles for a closed ring and antiperiodic angles for the exchanged relative
coordinate (`test/helpers/references.jl`).

**Validated by** `test/scenarios/reference_energies.jl`. The mode sum equals the direct
ring-polymer determinant and reaches the continuum results as M → ∞.
