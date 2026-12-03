# Derivations

This note derives every formula the sampler relies on: the target distribution, the
acceptance probability of each move, the energy estimators and the contact propagator's τ
derivative, and the canonical worm algorithm (§12). It starts from the thesis
(arXiv:2406.03959, Ch. 4) and states where the code departs from it. Every result names the test that validates it numerically.

## 1. Target distribution

The box is the torus [-L/2, L/2)^d of side L. There are N particles with M beads each, τ = β/M and
λ = ħ²/2m. A configuration X = (r, P) holds the bead positions r_{p,j} and the permutation
P, stored as `next`. The link leaving bead (p, j) ends at its successor s(p, j): bead
(p, j+1) for j < M, and bead (next[p], 1) for j = M.

The sampled weight is the discretised density matrix in the pair-product form (thesis,
sections "Path Integral Monte Carlo" and "Small-time propagator"):

    π(X) ∝ Π_{p,j} ρ_T(r_{p,j}, r_{s(p,j)}; τ) · Π_{p,j} exp(-τ V(r_{p,j})) · Π_{j} Π_{p<q} exp(u_{pq,j})

where

    ρ_T(x, y; t) = (4πλt)^{-d/2} Π_a Σ_n exp(-(Δ_a + nL)²/(4λt))

is the free propagator on the torus, with Δ the minimum-image difference of x and y and the
sum over the periodic images n of every coordinate. Its n = 0 term is the open-space
propagator ρ₀(x, y; t) = (4πλt)^{-d/2} exp(-|x - y|²/(4λt)). Further,

    u_{pq,j} = pair_action(U, |r|², |r′|², |r - r′|², τ, λ)

is ln(ρ_rel/ρ₀_rel) for the minimum-image relative displacements r and r′ of the pair's
link on slice j.

For bosons every permutation has weight +1, so P is sampled as a variable. Distinguishable
particles are sampled by leaving out `Permute`, which keeps P the identity.

**Periodic images.** ρ_T is the exact free propagator of the periodic box, and it obeys
the Chapman–Kolmogorov identity on the torus: integrating the product of the m links of a
segment over its interior beads gives ρ_T(x, y; mτ). For free particles π is therefore
exact at every M, and the partition function is the sum over the momenta 2πn/L.

The configuration stores wrapped positions only. Which image a link took is not part of
the state: it is summed over in the weight. For a link displacement Δ in one coordinate the
image next to the nearest one lies at L - |Δ| and carries the relative weight
exp(-L(L - 2|Δ|)/(4λτ)), about exp(-L²/(4λτ)) for a typical link (|Δ| of order √(λτ)). In a
box much larger than √(λτ) the sum reduces to its nearest term and ρ_T to the Gaussian of
the minimum-image distance; the code evaluates the other images only when they can change
the result in double precision (§3). When one time step can carry a particle half way
across the box, with probability erfc(L/(4√(λτ))) per link coordinate, the other images
contribute, and three places have to account for them:

- the moves, which draw every new link from the free walk in unwrapped coordinates and wrap
  afterwards, so that a wrapped link has the density ρ_T, images included (§3, §12);
- the weights of segments in the acceptance ratios, which are ρ_T(x, y; mτ) (§6, §12);
- the estimators that depend on the length of a link, which take its average over the
  images given the end points (§8, §9).

Quantities of one slice, such as the potential, the density and the pair distance
(`PairDistance`), are functions of the wrapped positions: the distance between two beads of
the same slice is their minimum-image distance on the torus, and no link enters it. They
need no image average.

A closed path can also wind around the box through many short links, and so can a segment
of several links between two fixed beads: every image n of ρ_T(x, y; mτ) is a different way
round the box, and for mτ of order L²/λ several of them carry weight. Using the nearest
image there instead would never propose a winding segment, and would bias the chain
against winding and long permutation cycles in a box comparable to the thermal wavelength.

**Pair action.** u is a function of the wrapped configuration: r and r′ are the
minimum-image separations of the pair on the two slices of the link, and dd = |r - r′|².
No move or estimator assigns a link an image, so the chain samples π with this u exactly at
any time step. What the images of the links decide is how close π comes to the density
matrix of the torus, and that depends on the kind of pair action.

- A primitive pair potential (`HarmonicPair`), u = -τ(U(r) + U(r′))/2, depends on the
  separations of single slices only. It is the primitive action of the periodic potential
  U(minimum image of r) and treats the pair exactly as the primitive action treats V: the
  image a link takes does not enter it. The exact finite-M reference is the transfer matrix
  with image-summed links and U of the minimum-image separation.
- A pair-product factor (`ContactInteraction2D`) is ρ_rel/ρ₀_rel of the relative link from
  r to r′. With image-summed links the relative link ends at r′ + mL, m = n_p - n_q, for the
  images n_p and n_q the two links take. With the scattering correction zero beyond the
  interaction range R < L/2 (`interaction_range`), every m ≠ 0 term is free, and the factor
  consistent with the image-summed links is 1 + P₀ (e^u - 1), with P₀ the probability under
  the free link weights, given the four end points, that the relative link ends at r′. π
  takes P₀ = 1, an error (1 - P₀)(e^u - 1) of the pair-product approximation, not of the
  sampling. Inside the range 1 - P₀ is bounded by the image weights of the two links,
  exp(-L(L - 2|Δ|)/(4λτ)) per coordinate, and by the weight of a link of length L/2 - R or
  more (below that length r′ - r is the difference of the two minimum-image links). Both
  are negligible when L/2 - R spans several link lengths √(2λτ), which is the condition for
  using the contact interaction in a box; no test covers it with coarse links.

**Validated by** `test/scenarios/free_bosons_periodic.jl`: the energy of free particles on
a ring with 6·10⁻⁵ of image weight per link, for each move, against the momentum sum, and
at four beads, where a link reaches half way round the ring with probability 0.05.
`test/scenarios/coarse_links_interacting.jl`: two particles with `HarmonicPair` on the same
ring at four beads, distinguishable and bosons, and particles in a stiff trap on a ring of L = 3.4
whose links, of thermal length 1.41, carry weight in other images: energy, virial energy, pair distance and exchange
against the transfer matrix of π.

## 2. Metropolis–Hastings, the move mixture and tuning

A move proposes X → X′ with density T(X → X′) and accepts with

    A(X → X′) = min(1, π(X′) T(X′ → X) / (π(X) T(X → X′)))

as in the thesis, section "Markov Chain Monte Carlo"

which satisfies π(X) T(X → X′) A(X → X′) = π(X′) T(X′ → X) A(X′ → X).

When several proposal paths lead from X to the same X′ (as in `Permute`, §5), it is enough
that each path k is accepted with its own ratio π(X′) T_k̄(X′ → X)/(π(X) T_k(X → X′)),
where k̄ is the reverse path of k. Then detailed balance holds path by path, and so does
the sum over paths.

`measure!` picks move i with probability wᵢ/Σw, independently of X (`select_and_step!`),
where wᵢ is the `weight` the move was built with.
The kernel Σᵢ (wᵢ/Σw) Kᵢ is a mixture of kernels that each satisfy detailed balance with
respect to π, so it satisfies it too.

Any positive weights give the same stationary distribution, so they are chosen for
efficiency. `Displace` moves all M beads of a cycle, while `Reshape`, `Permute` and the worm
moves act on a window. The default sets give each window move max(1, M/4) attempts per
displacement. This rule is empirical. The quantity measured is the gain

    gain(k) = (σ_E² t at equal weights) / (σ_E² t with every window move at weight k),

where σ_E is the error of the energy and t the CPU time, so a gain above one means weight k
reaches a given error sooner. Canonical default moves, default sizes:

| system | M | k = 2 | 4 | 8 | 16 | 32 | 64 |
|---|---|---|---|---|---|---|---|
| trap, N = 1, β = 1 | 10 | 1.07 | 1.10 | 0.93 | 0.95 | 0.87 | 0.72 |
| | 40 | 1.58 | 1.53 | 1.57 | 1.58 | 1.63 | 1.63 |
| trap, harmonic pair, N = 2, β = 1 | 10 | 1.06 | 1.03 | 0.87 | 0.81 | 0.69 | 0.72 |
| | 40 | 1.00 | 1.15 | 1.19 | 1.26 | 1.07 | 1.08 |
| free, N = 4, β = 1, L = 4 | 16 | 1.06 | 1.25 | 1.43 | 1.38 | 1.34 | 1.36 |
| trap, harmonic pair, N = 4, β = 4 | 8 | 1.04 | 1.19 | 1.12 | 1.05 | 1.02 | 0.99 |
| | 16 | 1.15 | 1.35 | 1.25 | 1.30 | 1.42 | 1.41 |
| | 32 | 1.23 | 1.45 | 1.36 | 1.42 | 1.52 | 1.40 |
| | 64 | 1.33 | 1.52 | 1.66 | 1.61 | 1.54 | 1.53 |
| | 128 | 1.25 | 1.37 | 1.46 | 1.57 | 1.79 | 1.65 |
| trap, contact, N = 8, β = 2 | 10 | 1.68 | 1.78 | 1.85 | 2.14 | 1.88 | 1.94 |
| | 20 | 1.48 | 1.84 | 1.92 | 2.03 | 2.27 | 2.33 |
| | 40 | 1.51 | 1.64 | 2.05 | 1.68 | 2.12 | 2.17 |
| square lattice, N = 16, β = 4 | 25 | 1.45 | 2.47 | 3.42 | 4.33 | 5.26 | 4.99 |
| | 50 | 1.64 | 2.71 | 3.86 | 4.20 | 4.71 | 5.76 |
| | 100 | 1.66 | 2.64 | 3.88 | 4.98 | 5.36 | 4.90 |

Each entry is the geometric mean over seeds (six for the first three systems, four for the
others) of runs of 1.5 s. The relative error of an entry is 5 to 15 %, so neighbouring
entries of a row are mostly indistinguishable. `benchmark/move_weights.jl` reproduces the
table.

What the table supports:

(i) Weighting the window moves up never loses for M ≥ 16, and the gain levels off instead
of peaking: beyond k ≈ 4 in the trap and beyond k ≈ 16 on the lattice the entries of a row
agree within their errors.

(ii) The level of the plateau is set by the system, not by M: about 1.5 for the harmonic
systems, 2 for the contact gas and 5 for the lattice.

(iii) At M = 10 the two smallest systems lose from k = 8 on. Their windows are two beads
long, so a window move changes one bead and many of them do less than one displacement.

The rule max(1, M/4) follows from (i) and (iii): it is the largest of the tested forms that
loses in no row. A constant weight of 8 or more loses at M = 10, and a constant of 4 or less
gives up a factor of two on the lattice. The rule is not optimal everywhere: on the lattice
at M = 25 it gives a gain of about 3 where 5 is available. The table does not show that the
best weight grows with M, and no cost argument is claimed for the rule: the default window
is itself M/4 beads, so the cost of a window move relative to a displacement does not depend
on M.

For the worm set, on the trap with a harmonic pair interaction (N = 4, β = 4, M from 8 to
128), the energy gain is between 1.0 and 1.4 for every k from 2 to 64 and shows no trend in
k. The gain in the error of the exchange fraction is between 1.0 and 1.6 with relative
errors of 10 to 25 %. Two of its entries are undefined, because a run returned a zero error
estimate. The worm weights are therefore known not to lose on this system, and nothing
more.

The move sizes (the `Displace` step and the `Reshape` window) adapt only inside
`thermalise!`. In `measure!` they are fixed, so the measured chain is a homogeneous Markov chain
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

On the torus the bridge between two beads is a mixture over the images of the end point
(§1): image n of coordinate a has probability exp(-(Δ_a + nL)²/(4λmτ)) / Σ_n′ exp(-(Δ_a +
n′L)²/(4λmτ)), independently for each coordinate because the Gaussian factorises, and given
the image the interior is the bridge B in unwrapped coordinates. The code draws the image
(`draw_image`), moves y_m to it, builds the bridge unwrapped and wraps afterwards. A
wrapped interior is reached from every unwrapped one that differs from it by box lengths,
and summing the unwrapped density over them turns each link factor ρ₀(τ) into ρ_T(τ). The
density of the proposal is then Π ρ_T(τ)/ρ_T(y₀, y_m; mτ), so with fixed end points the
kinetic part of π cancels in the acceptance exactly as for the open-space bridge, also
when single links reach across the box.

The image sum is evaluated relative to the nearest image as 1 + w. With
E = L(L - 2|Δ_a|)/(4λmτ) the nearest other image has relative weight exp(-E) and
w < 2.1 exp(-E). For E > 40 this is below 2⁻⁵³, so 1 + w is exactly 1 in double precision:
the other images cannot change the sum and could never be drawn, and the code evaluates
neither them nor a random number. A box much larger than the paths therefore runs the
nearest-image arithmetic unchanged.

The marginals of B follow from the Brownian bridge. Bead k has mean
y₀ + (k/m)(y_m - y₀), and two beads k ≤ l have covariance 2λτ k(m-l)/m per coordinate.

**Validated by** `test/moves/detailed_balance.jl` ("Lévy bridge samples the free bridge"),
which compares the sampled means and the full covariance matrix with these formulas.

## 4. `Displace`

**Proposal.**
1. Pick a particle uniformly, so its permutation cycle C is chosen with probability |C|/N.
2. Draw δ uniformly from [-Δ, Δ]^d with Δ ≤ L/2.
3. Translate every bead of C by δ, then wrap.

The reverse move picks a particle of the same cycle, with probability |C|/N because the
cycle structure is unchanged, and draws -δ with the same density (2Δ)^{-d}. With Δ ≤ L/2 the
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

**Validated by** `test/moves/detailed_balance.jl` ("Displace", with `Displace` at 90 %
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

## 6. `Permute`

**Proposal.**
1. Pick n₁ uniformly and j₀ uniformly. The window is m = clamp(slices, 2, M - 1) links,
   not random.
2. For every particle k, let x_k be bead (k, j₀) and E_k the bead m links further along k's
   chain (`chain_end`). Weight
   w(n₁, k) = ρ₀(x_{n₁}, E_k; mτ) ρ₀(x_k, E_{n₁}; mτ), and Σ(n₁; X) = Σ_k w(n₁, k).
   Here and below a propagator over the m links of a window is the torus propagator ρ_T of
   §1 (`free_log_propagator`), the normalisation of the bridge of §3.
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

**Validated by** `test/moves/detailed_balance_permute.jl` (with `Permute` at 80 % weight on two
bosons in the trap, with and without a harmonic pair interaction, against the exact
finite-M exchange probability and energy).

## 7. Pair pruning is exact

A pair term is skipped only when the triangle inequality on the torus bounds the start of
every link of the pair beyond the interaction range R. Under the `interaction_range`
contract such a term is exactly zero (ADR 0004). The sums are therefore unchanged bit for
bit.

**Validated by** `test/moves/pruning.jl` (identical chains with and without pruning).

## 8. Thermodynamic energy (`ThermodynamicEnergy`)

The partition function at fixed M is Z = ∫ dX π(X). Its logarithm has the τ dependence

    ln π = -(dNM/2) ln(4πλτ) + Σ_links Σ_a ln Σ_n exp(-(Δ_a + nL)²/(4λτ)) - τ Σ_{p,j} V + Σ_{j,p<q} u(τ)

The τ derivative of a link term is the average of (Δ_a + nL)²/(4λτ²) over the images,

    ⟨(Δ_a + nL)²⟩ = Σ_n (Δ_a + nL)² exp(-(Δ_a + nL)²/(4λτ)) / Σ_n exp(-(Δ_a + nL)²/(4λτ)),

the squared length of the link given its wrapped end points. With E = -∂ ln Z/∂β and
∂/∂β = (1/M) ∂/∂τ at fixed M:

    E = ⟨ dN/(2τ) - Σ_links Σ_a ⟨(Δ_a + nL)²⟩/(4λτ²M) + ΣV/M - Σ ∂_τ u / M ⟩

This is the docstring of `ThermodynamicEnergy` and `thermodynamic_energy`; the first value
of `link_image_moments` is Σ_a ⟨(Δ_a + nL)²⟩ and reduces to the squared minimum-image
distance when the other images have no weight (§3). The minimum-image distance alone would
overestimate the energy, because the longer images of a link are left out: for one free
particle on a ring with L = 2, β = 1 and M = 16 it gives 0.07175 against the exact 0.06997.
`pair_action_derivative` is ∂_τ u at fixed positions.

For `HarmonicPair`, u = -τ(U(r) + U(r′))/2 with U = κr²/2, so ∂_τ u = -(κ/2)(rr + rr′)/2,
as in the code.

**Validated by** every scenario test (exact finite-M energies); the image average by
`test/scenarios/free_bosons_periodic.jl` ("Links that reach across the box").

## 9. Virial energy (`VirialEnergy`)

Let S = -ln π with a primitive pair potential if there is one. Take the identity

    Σ_{p,j} ∫ ∂/∂r_{p,j} · (r_{p,j} e^{-S}) dX = 0

over the box. It holds when the density vanishes at the faces of the box; otherwise the
integral is the boundary term L n(±L/2) of each face, which enters the energy divided by 2τ.
A confining potential (`confining`) is necessary for this and not sufficient: the cloud
must also be narrow against the box. `VirialEnergy` therefore requires a confining
potential and a half side L/2 of at least six single-particle cloud sizes (`cloud_size`),
where a Gaussian cloud has fallen to exp(-18) of its central density. For one particle with
k = 10, β = 2, M = 4 in a box of L = 1.6, 2.5 cloud sizes, the estimator without this
condition reads 0.421 against an exact 0.7045, and the boundary term accounts for it. It gives
dNM = ⟨Σ r·∇S⟩.

The kinetic part of S is Σ_links f(D), with f(D) = -Σ_a ln Σ_n exp(-(D_a + nL)²/(4λτ)) for
the coordinate difference D of the two end points (§1). Every bead is the end of two links,
so Σ r·∇ of the kinetic part is Σ_links D·∇f(D), and

    D_a ∂f/∂D_a = D_a ⟨D_a + nL⟩ / (2λτ),

with ⟨·⟩ the image average of §8. The density vanishes at the faces, so a link with weight
has D equal to its minimum-image difference Δ. For the potential, r·∇V, and for the pair,
translation invariance turns r_p·∇_p U + r_q·∇_q U into r_pq·∇U(r_pq), with r_pq the
minimum-image separation when the beads stay within L/4 of the centre of the trap. Hence

    dNM = ⟨ Σ_links Σ_a Δ_a⟨Δ_a + nL⟩/(2λτ) ⟩ + τ⟨Σ_{p,j} r·∇V⟩ + τ⟨Σ_{j,p<q} r_pq·∇U⟩.

The kinetic term of §8 contains ⟨(Δ_a + nL)²⟩ = Δ_a⟨Δ_a + nL⟩ + X_a, with the excess

    X_a = ⟨nL (Δ_a + nL)⟩ = ⟨(Δ_a + nL)²⟩ - Δ_a⟨Δ_a + nL⟩.

Substituting the identity for the first part into §8 cancels dN/(2τ) and gives

    E = ⟨ (1/M) Σ_{p,j} [V + r·∇V/2] + (1/M) Σ_{j,p<q} [U + r·∇U/2] - Σ_links Σ_a X_a/(4λτ²M) ⟩

The excess is zero when a link has no weight in another image, and the estimator is then
the familiar one without a kinetic term. When one time step can carry a particle across the
box it is not: the images n ≠ 0 add to the squared length of the link and not to its virial
Δ·∇f, and leaving X out overestimates the energy (by 0.44 for one particle in the test
below, against an energy of 0.55). `link_image_moments` returns Σ_a X_a with the squared
length, and `virial_energy` evaluates it only when an image of some link can contribute,
the rule of §8, so in a large box the estimator is unchanged bit for bit.

This is exact at finite M for the primitive action. Permutations do not change it, because
every link enters in the same way for any `next`. The derivation needs a primitive pair
potential, so `supports_virial` is false for the pair-product contact propagator.
`pair_virial(U, rr)` returns U + r·∇U/2; for κr²/2 that is κr².

**Validated by** the harmonic scenario tests (virial estimate against the exact energy),
`test/scenarios/coarse_links_interacting.jl` (a stiff trap on a ring whose links carry
weight in other images, one particle and a pair, against the transfer matrix; without the
image term the virial estimator reads 0.498 against the exact 0.350)
and `test/system/interface.jl` (finite-difference `virial` and `pair_virial`).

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

## 12. Canonical worm algorithm

The thesis (sections "Worm algorithm" and "Worms algorithm in the Canonical ensemble")
extends the configuration space by open worldlines. The code implements the canonical
variant: N is fixed and the worm moves are Open/Close, Advance/Recede and the worm Permute.
Insert/Remove and the chemical potential belong to the grand-canonical ensemble and are not
implemented.

**Extended target.** A G-sector configuration Y = (r, P, h, g) is a Z configuration with a
worm: head bead h = (p_h, j_h) and gap 1 ≤ g ≤ M - 1. The g links that follow h along the
chain, and the g - 1 beads between them, are absent; the tail t is the bead g links after
h. Absent beads keep their storage (`Worm`), so N and the shape of r never change. The
weight of Y is the product of §1 over the present beads and links only:

    π(Y) ∝ C · Π_{present links} ρ₀ · Π_{present beads} e^{-τV} · Π_{present link pairs} e^{u}

with a constant C > 0. Any C leaves the Z-sector conditional distribution equal to §1,
because Z and G configurations are disjoint and C multiplies only the latter. Measurements
are therefore taken in the Z sector only (`measure!` skips the G sector), and C only controls
how long the chain stays in G. The code writes

    C = w (4πλm̄τ)^{-d/2} / (N M m̄)

with the dimensionless sector weight w of `OpenClose` and m̄ its largest gap. A potential
factor e^{-τV} per present bead is a choice of the G weight; it leaves the Z sector exact
and gives the same per-bead bookkeeping as the potential cache.

Because g < M the absent links lie on distinct slices, at chain positions j_h .. j_h + g - 1
from the head particle: on p_h, and past slice M on next[p_h] (`link_present`). Every pair
sum skips absent links, so a pair term counts only when both links are present.

**Pairing of moves.** Each complementary pair is one move: `OpenClose` opens in Z and closes
in G, `AdvanceRecede` advances or recedes with probability 1/2 each. The move is then picked
with the same probability in both directions and its selection weight cancels. Moves that do
not act in the current sector are skipped (the identity kernel), so the mixture of §2 still
satisfies detailed balance.

### 12.1 `OpenClose`

**Open** (Z → G). Pick the head bead uniformly among N·M and g uniformly in 1..m̄, then
remove the g links and g - 1 beads after it. T_open = 1/(N M m̄).

**Close** (G → Z), if g ≤ m̄. Regrow the gap as a free bridge (§3) from head to tail:

    T_close = Π_{gap links} ρ₀(τ) / ρ₀(h, t; gτ)

The pair is unique in both directions: closing Y gives back the X it was opened from, and
opening at h with gap g gives back Y. With W_Z/W_G = Π_{gap} ρ₀ · e^{-τΣV_int} · e^{Σu_gap},

    A_close = min(1, ρ₀(h, t; gτ) e^{-τΣV_int + Σu_gap} / (C N M m̄))
            = min(1, (m̄/g)^{d/2} e^{-|h - t|²/(4λgτ)} e^{-τΣV_int + Σu_gap} / w)

The propagator over the gap is ρ_T of §1, so e^{-|h - t|²/(4λgτ)} stands for the sum over
the images of the tail, Π_a Σ_n e^{-(Δ_a + nL)²/(4λgτ)}; the same holds for the window
propagators χ of `Swap` below.

and A_open is the inverse ratio with the removed beads and links. This is the thesis's
Open/Close acceptance at μ = 0, written with the dimensionless w.

### 12.2 `AdvanceRecede`

**Advance** by k links, k uniform in 1..K with K = min(slices, M - 2), allowed if k < g.
Append a free random walk of k steps of variance 2λτ to the head (`free_walk!`); the k new
beads fill the first k absent beads. Its density is Π_{new links} ρ₀(τ), which equals the
thesis's head drawn from ρ₀(h, ·; kτ) followed by a bridge.

**Recede** by k, allowed if g + k < M: remove the last k links and beads; the new head is the
bead k links before the old one (on the predecessor of p_h past slice 1).

The constraints are each other's inverse: advancing by k from gap g gives gap g - k, from
which receding by k needs g < M; receding by k from g gives g + k, from which advancing by k
needs k < g + k. Both directions are picked with probability (1/2)(1/K), and

    A_advance = min(1, e^{-τΣV_new + Σu_new}),     A_recede = min(1, e^{τΣV_removed - Σu_removed})

because the walk density cancels the kinetic weight of the new links. In the thesis the two
also carry e^{±kτμ}, which is one at μ = 0.

### 12.3 `Swap`

With m = min(slices, M - 1) links, for each particle k ≠ p_h let δ_k be its bead on slice
j_h and α_k the bead m links further on its chain (`chain_end`), with
χ_k = ρ₀(h, α_k; mτ) and Σ = Σ_{k ≠ p_h} χ_k. Pick k = d with probability χ_d/Σ, remove the
path δ_d → α_d, grow a free bridge h → α_d and make δ_d the head (`exchange_tails!` from slice
j_h + 1, so the old gap and tail follow δ_d). The gap g is unchanged.

**Every candidate is valid.** The absent beads lie at chain distances 1..g - 1 < M from h, on
p_h and next[p_h]; the path of a k ≠ p_h covers slices j_h..M of k and slices
1..j_h + m - M < j_h of next[k]. It therefore meets neither an absent bead nor the tail
(distance g < M), and it cannot reach h because m < M. In the new configuration the same
holds for every k ≠ d, the old head included, so the candidate sets are each other's
reverse.

**Densities.** Forward: (χ_d/Σ) · Π_{new} ρ₀ / ρ₀(h, α_d; mτ) = Π_{new} ρ₀ / (c Σ) with c the
normaliser dropped from χ. Reverse, from δ_d picking p_h with α′ = α_d:
Π_{old} ρ₀ / (c Σ′), where Σ′ = Σ_{k ≠ d} ρ₀(δ_d, α′_k; mτ) and α′_k = α_k for k ∉ {p_h, d}
(their end beads are outside the exchanged slices). The weight ratio is
Π_{new} ρ₀ / Π_{old} ρ₀ · e^{-τΔΣV + ΔΣu}, so

    A = min(1, Σ/Σ′ · e^{-τΔΣV + ΔΣu})

as in the thesis. Exactly one link per slice changes (old δ → α against new h → α), so the
pair change has no cross term; the head chain's present links beyond the gap count as
partners.

### 12.4 Mixing, and the thesis bias

The open ratio of a stretched link grows as e^{|h - t|²/(4λgτ)}; under the Z distribution its
variance is infinite for g < M/2. A worm opened there closes only once the head has moved, so
sojourns in G are heavy-tailed when nothing else moves the head, and a single chain's
binning error of the G-sector fraction is not reliable. The tests estimate that fraction
from independent replicas. The tail moves only through the Z sector, and the canonical moves
act in Z only; acting on the present part of a worm is left to a later change.

The thesis found the energy biased once Advance/Recede joined Open/Close (section "Worms
algorithm" of the implementation chapter). The acceptances above agree with the thesis at
μ = 0, so the formulas were not the cause. The worm code in this repository's history
(`src/updates/worms/`, deleted in commit 6e20104) cannot be rerun, and it is not certain that
it produced the thesis tables. Two defects are visible in it. Its canonical restriction
compared the time slices of head and tail (`advance-recede.jl`), with `mod(jₘ, M)` deciding
whether the head passed the tail; with the default step limit of N·M slices a step of M or
more slices could pass it unnoticed and change N. Its pair action, `interaction_action!` on
a `Float64` accumulator, could not change the accumulator and so did nothing. Here the
restriction is the gap condition 1 ≤ g ≤ M - 1, symmetric by construction, and the
implementation is validated directly.

**Validated by** `test/moves/detailed_balance_worm.jl`: `OpenClose` and `AdvanceRecede`
dominating the chain on one trapped particle, against the exact energy and the exact
G-sector probability P(G)/P(Z) = C·M·Σ_g w(M - g)^d / z^d (open-chain weights w by a
tridiagonal determinant, `test/helpers/references.jl`); `Swap` dominating on two
trapped bosons with κ = 0 and κ = 2, the only move that changes the permutation there,
against the exact exchange probability and energy. Mutants that drop (m̄/g)^{d/2} from Close,
drop Σ/Σ′ from `Swap`, double the walk variance or drop the potential of the new beads
each fail these tests. `test/moves/pruning.jl` checks pruned and unpruned worm chains are
bit-identical, and `test/moves/worm.jl` the sector bookkeeping.

## 13. Winding number (`WindingNumber`)

Follow a permutation cycle of k particles through its kM links in unwrapped coordinates,
adding the displacement of each link in turn. The walk ends on a periodic image of its
first bead, so the displacements of the cycle add up to a lattice vector of the torus.
Summed over all cycles of a closed path, W_a = (1/L) Σ_links (displacement)_a is the
winding number: how many times the paths go round the box in coordinate a.

**W is not a function of the configuration.** The configuration stores wrapped beads, and
the weight of a link is the sum over its images (§1). The link l with minimum-image
displacement Δ_l in coordinate a went to the image n with probability

    p_l(n) = exp(-(Δ_l + nL)²/(4λτ)) / Σ_n′ exp(-(Δ_l + n′L)²/(4λτ))

independently of every other link and coordinate, because π is a product over links and the
image sum of each factor is a product over coordinates. The winding of the path is then

    W_a = W⁰_a + Σ_l n_l ,      W⁰_a = (1/L) Σ_l Δ_l

with W⁰ the integer winding of the path that takes the nearest image of every link. Any
average of a function of W is the average over configurations of its conditional
expectation over the n_l, which the estimators evaluate in closed form:

    E[W_a² | X] = (W⁰_a + Σ_l ⟨n_l⟩)² + Σ_l Var(n_l)
    P(W_a = w | X) = (δ_{W⁰_a} ∗ p_1 ∗ p_2 ∗ … )(w)

with ⟨n_l⟩ = (⟨X_l⟩ - Δ_l)/L and Var(n_l) = Var(X_l)/L² from the moments of the link
displacement X_l = Δ_l + n_lL that the energies use (`image_moments`), and ∗ the convolution
over the integers (`spread_over_images!`). `estimate` averages Σ_a E[W_a² | X], and `distribution`
the conditional distribution, over the samples. Averaging over the images instead of
drawing them leaves the mean unchanged and can only lower the variance.

In a box much larger than √(λτ) every p_l is one at n = 0 in double precision, W = W⁰, and
a sample is the integer winding of the stored path. The code finds the longest link
coordinate while it sums the displacements and takes that branch when no image can
contribute (`images_vanish`, the rule of §3), so the image terms cost nothing there.

The convolution is carried on W - W⁰ and is exact. Each link moves it by at most the image
reach r of the box, the largest |n| whose weight can change a sum of at least one in double
precision (`image_reach`): the image terms n are largest at |Δ| = L/2, where they are
exp(-cL²n(n-1)) + exp(-cL²n(n+1)) with c = 1/(4λτ). The N M links of one coordinate
therefore keep W - W⁰ within ± N M r, and the buffers of `WindingNumber` have that length,
so no partial sum leaves them. After each link the entries at either end that are exactly
zero are dropped from the range carried, which leaves every sum unchanged bit for bit. The
range then follows the spread of the distribution where it is representable in double
precision, of order √(N M) windings, instead of growing by the reach of every link, and a
sample costs of order (N M)^{3/2} rather than (N M)² operations. Only at the end are the windings outside -wmax..wmax left out, so the
reported P(W) does not depend on wmax beyond that conditioning. A fixed window around
-wmax..wmax would not do: partial sums of the link images leave it and come back, and on a
ring with L²/(4λτ) = 2 and M = 256 a margin of 8 windings lost about 1 % of P(-2) for
wmax = 2.

The nearest-image winding alone is biased when links carry image weight. For one free
particle on a ring with L = 2, β = 1 and M = 4 (5 % per link) it reads ⟨W²⟩ = 0.171 and
P(0) = 0.83, where the exact values are 0.215 and 0.787.

Two properties follow.

- `Displace` translates a whole cycle, keeps every Δ_l and so keeps the conditional
  distribution of W (§4).
- The distribution of W changes through segments redrawn between fixed beads: `Reshape`,
  `Permute` and the closing moves of the worm draw the image of the end point with its
  exact weight (§3), so no dedicated winding move is needed.

W belongs to closed paths; `measure!` samples in the Z sector only.

**Exact reference.** For ideal bosons a cycle of k particles is one free path of length kβ.
A twist φ of the boundary condition along one coordinate multiplies a path of winding W by
e^{iφW} and shifts the momenta of that coordinate to (2πm + φ)/L, so

    z_k(φ) = [Σ_m exp(-kβλ((2πm + φ)/L)²)] · [Σ_m exp(-kβλ(2πm/L)²)]^{d-1}

and the canonical recursion Z_n(φ) = (1/n) Σ_k z_k(φ) Z_{n-k}(φ) gives the characteristic
function ⟨e^{iφW_a}⟩ = Z_N(φ)/Z_N(0). Its Fourier coefficients are the probabilities P(W_a).
For one particle this is P(W) ∝ exp(-W²L²/(4λβ)), the Poisson resummation of z_1(φ). Free
links are exact at any M (§1), so the reference does not depend on M
(`free_boson_winding` in `test/helpers/references.jl`).

**Validated by** `test/scenarios/free_bosons_periodic.jl`: ⟨W²⟩ and P(W) of four bosons in
a box of the size of the thermal wavelength with the explicit, the canonical and the worm
move sets, of one particle on a short ring, of one, two and three bosons at M = 4,
where every link carries image weight, with canonical and worm moves, and of one and two
bosons at M = 3 in a box of one coarse time step (L²/4λτ = 1.5), where the images ±2 of a
link carry weight; summing the links over the images ±1 only fails the last by eight times
its tolerance.
`test/observables/winding.jl` checks that a sample is an integer in a large box and an
image average in a small one, that `Displace` keeps it, that a trapped path has W = 0, and
that the distribution on -2..2 is the same whether it is reported with wmax = 2 or 40 on a
ring where the winding given the beads spreads over ±10 and beyond.

## 14. Superfluid fraction (`SuperfluidFraction`)

Let the walls of the box move with a small velocity v. The normal component follows them
and the superfluid stays at rest, so the superfluid fraction is the part of the mass that
does not respond: ρ_s/ρ = (∂²F_v/∂v²)/(Nm) with F_v the free energy in the frame of the
walls (Pollock and Ceperley, Phys. Rev. B 36, 8343 (1987)). In that frame the density matrix
is the one at rest with a phase: a path that ends at an image of its start, displaced by
LW, carries the factor e^{i m v·LW/ħ}. Hence

    e^{-β(F_v - F_0)} = ⟨e^{i m v·WL/ħ}⟩ ,    β (F_v - F_0) = (m²L²/2ħ²) ⟨(v·W)²⟩ + O(v⁴)

and, with ⟨(v·W)²⟩ = v²⟨W²⟩/d for a cubic box and λ = ħ²/2m,

    ρ_s/ρ = m L² ⟨W²⟩ / (ħ² β d N) = L² ⟨W²⟩ / (2 d λ β N)

with W the winding vector of §13. This is the docstring of `SuperfluidFraction`. W enters
through ⟨W²⟩ alone, so every sample is the conditional mean square E[W² | X] of §13, with
the images of the links summed over; in a box much larger than √(λτ) it is the squared
integer winding of the stored path. The
phase factor is the twist φ = m v L/ħ of §13, so the estimator is the curvature of
ln Z_N(φ) at φ = 0 and the exact reference of §13 applies unchanged.

The estimator needs the translation of the walls to be a symmetry of the paths' boundary
condition only: an external potential that is periodic in the box moves with the walls and
is allowed, and then ρ_s/ρ is below one even at zero temperature. A confining potential
keeps the paths away from the boundary, every W is zero and the estimator returns zero
whatever the system does; the constructor rejects it. A trapped system needs the area
estimator of the non-classical moment of inertia instead (§15).

In an optical lattice the walls carry the lattice, so ρ_s/ρ is the superfluid stiffness of
the bosons in the lattice in units of the free mass: m/m* at zero temperature for ideal
bosons, with m* the effective mass at the bottom of the lowest band. ⟨W²⟩ is summed over the
d box axes, so the estimator is the trace of the superfluid tensor divided by d. The lattice
must fit the box a whole number of times; otherwise the potential has a seam at the box
edge, and the paths that wind cross it.

In a finite box the fraction is positive at every temperature. For one free particle on a
ring, ⟨W²⟩ follows from P(W) ∝ exp(-W²L²/(4λβ)): the fraction tends to one for
4λβ ≫ L² and vanishes as exp(-L²/(4λβ)) for a large ring.

**Validated by** `test/scenarios/free_bosons_periodic.jl`: four ideal bosons in two
dimensions with each move set (exact fraction 0.2018), one particle on a short ring (exact
fraction 0.8601), and the same ring at M = 4 with one, two and three bosons and canonical
and worm moves, where the squared nearest-image winding would read 0.686 for one particle. `test/observables/winding.jl` checks the prefactor against
`WindingNumber` with d = 3 and λ ≠ 1/2, and the rejection of a trap.

## 15. Rotational superfluid fraction (`RotationalSuperfluidFraction`)

Let the system rotate slowly with angular velocity ω about the axis through the origin
normal to the plane of the first two coordinates. The normal component turns with it and the
superfluid does not, so the superfluid fraction is the non-classical part of the moment of
inertia, ρ_s/ρ = 1 - I/I_cl, with I = (1/β) ∂² ln Z(ω)/∂ω² at ω = 0 for Z(ω) = Tr e^{-β(H - ωL_z)},
and I_cl = m⟨Σ_i r⊥,i²⟩ the classical moment of inertia (Sindzingre, Klein and Ceperley,
Phys. Rev. Lett. 63, 1601 (1989)).

**The rotating path integral.** e^{τωL_z} turns a point by the imaginary angle -iτω. Put
one such factor on every link: the free propagator of the link from r to r' becomes
ρ₀(r, R r'), and with r·R r' = cosh(τω) r·r' + i sinh(τω) (r × r')·ẑ in the plane, the log of
the weight of the link changes by

    f_l(ω) = [(cosh τω - 1) r_l·r_{l+1} + i sinh(τω) (r_l × r_{l+1})·ẑ] / (2λτ)

in the in-plane coordinates. With F = Σ_l f_l, ∂² ln Z/∂ω² = ⟨F''⟩ + ⟨F'²⟩ - ⟨F'⟩² at ω = 0,
F'(0) = i Σ_l (r_l × r_{l+1})·ẑ/(2λ) = iA/λ with A = ½ Σ_l r_l × Δr_l the area the paths
sweep, ⟨A⟩ = 0 because reversing every path is a symmetry of π, and F''(0) = (τ/2λ) Σ_l r_l·r_{l+1}.
Hence

    I = -⟨A²⟩/(λ²β) + (1/(2λM)) ⟨Σ_l r_l·r_{l+1}⟩ .

With m = 1/2λ, I_cl = (1/(2λM)) ⟨Σ_beads r⊥²⟩ is the bead average, and Σ_l r_l² = Σ_l r_{l+1}²
over the links of closed paths, so

    ρ_s/ρ = 1 - I/I_cl = ⟨Σ_l |Δr⊥,l|²/(4λM) + A²/(λ²β)⟩ / ⟨Σ_beads r⊥²/(2λM)⟩ .

This is the docstring of `RotationalSuperfluidFraction`. The ratio of the two averages is
accumulated by `RatioAccumulator`, whose error is that of the linearised series
(a - R b)/⟨b⟩ under the same blocking as `BinningAccumulator`.

**Exact at finite M.** For a potential symmetric under the rotation, L_z commutes with V
and with the kinetic energy, so the rotated links make Z_M(ω) = Tr[ρ_τ^M e^{βωL_z}] with ρ_τ
the primitive one-step operator: the estimator is the curvature of the free energy at the
bead count of the run, not only in the limit τ → 0. The link term Σ|Δr⊥|²/(4λM) is what makes
it so. It tends to Nτ for free links and vanishes as τ → 0, where the estimator becomes the
area formula 4m²⟨A²⟩/(βħ²I_cl) of the literature, but at finite M it is not small. For one
particle in the 2D trap at β = 1 and M = 10 it is 0.0412 ± 0.0002 of the exact fraction
0.1476, and the area formula alone reads 0.1059 ± 0.0009 on the same chain, 48σ below; for
three bosons at β = 2 and M = 16 the area formula reads 0.568 ± 0.007 against 0.672. For a potential that is not symmetric the
estimator is the curvature of the discretised Z_M(ω) of the same rotated links.

**The box.** The derivation is for a trap in free space: the rotation turns the free
propagator of each link, and the area and r⊥ are measured from the trap centre. The run
samples the torus, and the two coincide when (i) no bead comes near the box edge, so that
the stored coordinates are the unwrapped ones, the trap has no seam and r × Δr is the area
of the path, and (ii) no link has weight in another image (§1, `images_vanish`), so that
the torus propagator of every link is the free one in double precision. For a trapped cloud
far smaller than the box both hold: (ii) needs |Δ| < L/2 - 20/(cL) for every link,
c = 1/(4λτ), which links of length √(2λτ) meet unless the box is a few thermal steps wide,
and (i) is the stronger condition. Then the estimator is exact as it stands, and the image
moments that the energies use (§8) would return the minimum-image values bit for bit; there
is nothing to average. When (i) fails, the rotation about the trap centre is not a symmetry
of the sampled system, which is a lattice of traps with seams, and no image average repairs
the estimator. The constructor therefore requires, besides a confining potential and at
least two dimensions, a half side L/2 of at least six single-particle cloud sizes
(`cloud_size`), the margin of the virial estimator (§9). This is necessary and not
sufficient, since a repulsive interaction widens
the cloud beyond that size. For one particle at β = 1, M = 10 (cloud ⟨x²⟩ = 1.08
per coordinate), boxes of L = 13, 40 and 400 give bit-identical chains and the exact
fraction within 1.3σ, while L = 6 reads 0.192 ± 0.0015 and L = 4 reads 0.373 ± 0.003
against 0.1476. A system in a periodic box takes the winding estimator (§14).

A trapped system has a
positive fraction without exchange: one quantum particle in its ground state does not
respond to the rotation, so I/I_cl = 2βħΩ n(n+1)/(2n+1) with n the Bose factor of the trap,
which tends to zero at low temperature.

**Local fraction.** Write the numerator as a sum over links, each link l adding
|Δr⊥,l|²/(4λM) + A a_l/(λ²β), with a_l = ½ r_l × Δr_l its share of the area, and the
denominator as a sum over beads of r⊥²/(2λM). Binning both by the distance r⊥ of the first
bead of the link gives the local fraction ρ_s(r)/ρ(r) of `distribution`. Weighted by the
denominator its average is the global fraction whenever every bead lies within `rmax`. The
split is a choice: a link could equally be binned at its other end, and the local values
can be negative. Only the weighted average is the response to a rotation (Kwon, Paesani and
Whaley, Phys. Rev. B 74, 174522 (2006), for the area part).

**Exact reference.** For ideal bosons a cycle of k particles is a ring of n = kM beads.
In the plane, u = x + i·y is one complex ring whose closing link is turned by the angle
-ikβω, so its modes are e^{iθ_j} with θ_j = (2πj - ikβω)/n and

    z_k(ω) = Π_j 1/(2cosh φ - 2cos θ_j) = 1/(2cosh(nφ) - 2cosh(kβω)) ,   2cosh φ = 2 + τ²Ω²

for the trap frequency Ω, times the ring of the third coordinate in three dimensions. The
recursion Z_n = (1/n) Σ_k z_k Z_{n-k} and its second derivative, with z_k''(0) =
2k²β² z_k(0) z_k^plane(0), give I = Z_N''/(βZ_N); the cycle-weighted bead variance gives
I_cl (`trapped_bosons_rotation` in `test/helpers/references.jl`). The closed form is checked
against a finite difference of the product over the modes and against the continuum value
for one particle (`test/scenarios/reference_energies.jl`).

**Validated by** `test/scenarios/harmonic_trap_rotation.jl`: one particle in the 2D trap,
and three bosons in two and three dimensions with the canonical and the worm moves.
`test/observables/rotation.jl` checks the systems the estimator accepts, that the local
fraction in a single bin is the global one, that the estimate does not depend on the box
once the cloud is far from its edges, and that a box the cloud reaches is refused.
