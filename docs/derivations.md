# Derivations

This note derives every formula the sampler relies on: the target distribution, the
acceptance probability of each move, the energy estimators and the contact propagator (its
table, τ derivative and validity range, §10), the canonical worm algorithm and its G-sector
estimators (§12), the grand-canonical worm and the compressibility (§12.8), the estimators
per particle in the grand-canonical ensemble (§12.9), the whole worldlines that the worm gains
and loses inside exchange cycles (§12.10), the winding number and the superfluid fractions
(§13 to §15), the error estimate (§16), the fourth-order actions (`TakahashiImada` §17 and
`Chin` §23), the pair propagators for 1D contact, hard rods, inverse-square and general
isotropic potentials (§18 to §20), non-reversible parallel tempering (§21), the Luttinger
parameter from zero modes (§22), side-by-side chains (§24), population annealing (§25),
multi-try and event-chain worldline moves (§26 and §27), checkerboard domain decomposition
and parallel permutations (§28 and §29), 3D Ewald sums for Coulomb and dipolar interactions
(§30), the density imaginary-time correlation function (§31), and the static structure factor
(§32). It starts from the thesis (arXiv:2406.03959, Ch. 4) and states where the code departs
from it. Every result names the test that validates it numerically.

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

**Pair action.** u is a function of the wrapped configuration, read from the four bead
positions of the pair's two links by `link_geometry`. For a primitive pair potential r and
r′ are the minimum-image separations of the pair on the two slices. For a pair propagator
they are the ends of one relative link, as derived below. No move or estimator assigns a
link an image, so the chain samples π with this u exactly at any time step. What the images
of the links decide is how close π comes to the density matrix of the torus, and that
depends on the kind of pair action.

- A primitive pair potential (`HarmonicInteraction`), u = -τ(U(r) + U(r′))/2, depends on the
  separations of single slices only. It is the primitive action of the periodic potential
  U(minimum image of r) and treats the pair exactly as the primitive action treats V: the
  image a link takes does not enter it. The exact finite-M reference is the transfer matrix
  with image-summed links and U of the minimum-image separation.
- An exact pair propagator (`is_exact_propagator`, such as `ContactInteraction`)
  is ρ_rel/ρ₀_rel of one path of the relative coordinate. For two particles p and q with
  minimum-image links Δ_p and Δ_q, the weight of one time step on the torus is, per
  coordinate,

      W = Σ_{n,m} ρ₀(Δ_p + nL) ρ₀(Δ_q + mL) R(x → x + D + (n - m)L),   D = Δ_p - Δ_q,

  with x an image of the separation on the first slice and R the relative factor with
  contact at every multiple of L. The terms with n = m move the centre of mass by a box
  length and share the relative link of the term n = m = 0. π keeps that relative link,
  of displacement D, and evaluates R against one image of contact: `link_geometry` keeps the
  end nearer to contact at its minimum image and reaches the other by D. In one dimension
  this is the image nearest the midpoint of the link, which minimises (x - c)(x′ - c) and
  so maximises the touching probability exp(-(x - c)(x′ - c)/σ) over the images c, with
  σ = 2λτ. In the common case D = r′ - r for the minimum images r, r′ of the separation on
  the two slices, and the link is (r, r′). They differ by a box length when the relative
  coordinate passes the antipode in a way the separations do not show, for instance when
  the particles move apart by more than L/2: then (r, r′) would be a link through contact
  of free weight exp(-(r′ - r)²/(4σ)), while the weight of the two links is that of D.

  Two kinds of terms are left out. (i) The terms n ≠ m. Relative to the term n = m = 0 the
  free weight of an image of one link is at most exp(-L(L - 2|Δ|)/(4λτ)), and that term has
  weight exp(-Δ²/(4λτ)) relative to a link of zero length, so the image weighs at most
  exp(-(L - |Δ|)²/(4λτ)) ≤ exp(-L²/(16λτ)) = exp(-L²/(8σ)) relative to a link of zero
  length; since 0 ≤ R ≤ 1 for a repulsive interaction, this bounds its effect on W. (ii) The
  other images of contact. For any image c other than the nearest, |μ - c| ≥ L/2 for the
  midpoint μ, so the probability that the relative link touches it is
  exp(-((μ - c)² - D²/4)/σ) ≤ exp(-(L² - D²)/(4σ)), and the relative link has free weight
  at most exp(-(Δ_p² + Δ_q²)/(4λτ)) ≤ exp(-D²/(4σ)): the product is at most exp(-L²/(4σ)).
  Per coordinate and link, the left-out weight is therefore below exp(-L²/(8σ)) relative to
  a link of zero length: e⁻⁸ = 3.4·10⁻⁴ at L = 8√σ, the box `System` requires of a pair
  propagator (§18), and 2·10⁻⁸ at L = 12√σ. For a finite range R < L/2 (`interaction_range`) the terms
  (ii) vanish and those of (i) need a link longer than L/2 - R.

  Keeping every term of (i) instead would replace the factor by Σ_k P_k R(x → x + D + kL),
  with P_k the probability under the free link weights, given the four end points, that
  n - m = k: exact for two particles up to (ii). It costs a pair action for every k with
  weight, and the τ-derivative of a logarithm of a sum, on every link the images reach.

In d ≥ 2 the nearer end is chosen by |r| against |r′|, the same rule in every coordinate.
Where |r| = |r′| and D differs from r′ - r the reading jumps, by at most the left-out
weight (ii), and not at all for a propagator of range below L/2, whose action is zero there.

**Validated by** `test/scenarios/free_bosons_periodic.jl` (free particles on a ring whose
links carry image weight, against the momentum sum) and
`test/scenarios/coarse_links_interacting.jl` (a harmonic pair and a stiff trap on rings with
coarse links, against the transfer matrix of π).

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
moves act on a window. The default sets give each window move max(1, M/2) attempts per
displacement. This rule is empirical (ADR 0048). The quantity measured is the cost

    cost = ⟨σ²⟩ S × (time per step),

where ⟨σ²⟩ is the mean over replicas of the squared error (`estimate`) of a chain of S steps,
for the energy and for the exchange fraction (`PermutationCycles`). Each configuration runs
192 replicas, each thermalised for 10⁵ steps with the weights under test and measured for
S = 2·10⁵ steps; the time per step is measured separately on one thread, the weights of one
system alternated, as the minimum over rounds. The gain of a weight is the cost at the
previous rule max(1, M/4) divided by its own, so a gain above one reaches a given error
sooner. Gains of every window move at weight M/2 and M, energy / exchange fraction, with
bootstrap errors that include the spread of two timings:

| system | set | M | M/2 | M |
|---|---|---|---|---|
| trap, N = 1, β = 1 | canonical | 10 | 0.96(1) / - | 0.89(1) / - |
| | | 40 | 0.99(3) / - | 0.99(2) / - |
| trap, harmonic pair, N = 2, β = 1 | canonical | 10 | 0.97(2) / 0.99(2) | 0.91(2) / 0.97(1) |
| | | 40 | 0.97(2) / 0.97(2) | 0.96(2) / 0.94(2) |
| free, N = 4, β = 1, L = 4 | canonical | 16 | 1.01(2) / 0.92(2) | 1.03(2) / 0.83(1) |
| trap, harmonic pair, N = 4, β = 4 | canonical | 16 | 1.08(2) / 1.09(2) | 1.09(2) / 1.11(2) |
| | | 64 | 0.97(4) / 0.99(4) | 1.01(4) / 1.02(4) |
| | worm | 16 | 1.06(2) / 1.09(2) | 1.15(2) / 1.21(3) |
| | | 64 | 1.05(3) / 1.03(3) | 1.09(2) / 1.06(2) |
| trap, harmonic pair, N = 24, β = 4 | worm | 16 | 1.27(3) / 1.29(3) | 1.61(4) / 1.65(5) |
| trap, contact, N = 8, β = 2 | canonical | 10 | 1.19(2) / 1.15(2) | 1.27(2) / 1.23(2) |
| | | 20 | 1.12(2) / 1.09(2) | 1.19(2) / 1.14(2) |
| | | 40 | 1.04(2) / 1.05(2) | 1.13(2) / 1.12(3) |
| | worm | 20 | 1.08(2) / 1.07(2) | 1.17(2) / 1.15(2) |
| | | 40 | 1.01(2) / 0.98(2) | 0.97(4) / 0.99(4) |
| square lattice, N = 16, β = 4, L = 8 | canonical | 25 | 1.17(2) / 1.14(3) | 1.25(2) / 1.26(3) |
| | | 50 | 1.09(5) / 1.07(5) | 1.23(3) / 1.19(4) |
| | | 100 | 1.08(2) / 1.10(3) | 1.09(2) / 1.12(2) |
| | worm | 25 | 1.18(2) / 1.20(3) | 1.28(3) / 1.33(3) |
| | | 50 | 1.12(3) / 1.14(3) | 1.18(2) / 1.23(3) |
| square lattice, N = 36, β = 4, L = 12 | worm | 25 | 1.29(3) / 1.27(3) | 1.38(3) / 1.37(3) |
| ring lattice, N = 16, β = 4, L = 10 | canonical | 50 | 1.09(2) / 1.07(3) | 1.15(2) / 1.13(2) |
| | worm | 50 | 1.17(2) / 1.05(3) | 1.23(2) / 1.14(2) |

The trap of one particle has no exchange. The lattices are `OpticalLattice(4.0, ·; scale =
0.5)` with `lattice_angles(1)` (square) and `lattice_angles(25)` (ring).

ADR 0048 reads the table. The cost in steps hardly depends on the weight above M/4, so the
gain is in the time per step: a displacement of a cycle costs 3 to 5 window moves where cycles
are long and every bead has neighbours. Where `Displace` carries the decorrelation, in the
small traps, heavier weights lose. M/2 gains on every lattice, contact gas and many-particle
trap and loses at most 8 %; M gains a further factor of up to 1.3 on many particles but loses
up to 17 % on the free gas. The rule is max(1, M/2). Separate weights per worm move trade one
observable for the other, so all window moves of the worm set share one weight.

The move sizes (the `Displace` step and the `Reshape` window) and the sector weight of
`OpenClose` (§12.4) adapt only inside `thermalise!`. In `measure!` they are fixed, so the measured chain is a homogeneous Markov chain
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

Below E = 40 the images follow from two exponentials. Image n + 1 of Δ ± nL has the weight
of image n times exp(-cL(L ± 2Δ)) exp(-2ncL²), with c = 1/(4λmτ), so the first pair,
exp(-cL(L ± 2Δ)), and the product of its two members, exp(-2cL²), give every further image
by multiplication. For |Δ| ≤ L/2 every factor is at most one, so nothing overflows, and a
factor that underflows belongs to an image that cannot change 1 + w. The ratio between
successive images is itself a running product, so the roundings accumulate twice over and
image n carries a relative error of order n²·2⁻⁵³ (measured: about 0.17 n² units in the last
place), where the exponential of each term had one of order (exponent)·2⁻⁵³. The weight of
image n falls as exp(-cL²n²) at least, so the error of the sum stays at a few units in the
last place; the sum stops after at most 64 images. The segment weight `torus_log_propagator` multiplies the factors 1 + w of its
coordinates and takes one logarithm, none when every factor is one. Against the image sum in
BigFloat it agrees to 8 units in the last place from cL² = 0.01, the smallest spread the
64 images cover, to cL² = 10⁴ and across the crossover at E = 40
(`test/system/torus_propagator.jl`).

The 64 images cover a segment of m links when cL² = L²/(4λmτ) ≥ 40/64², the spread at which
image 64 has relative weight e⁻⁴⁰. The windows of `Reshape`, `Permute` and `Swap` and the gap
of the worm span at most M - 1 links, and the closed loop that starts each worldline spans M,
so no image sum reaches beyond t = β. `System` therefore requires (64 L)² ≥ 160 λβ, that is
L ≥ 0.198 √(λβ), about 1/18 of the thermal wavelength, and every image sum of an admitted box
is complete. A cut-off that grows with t instead would need √(37/cL²) images, and the
rounding of the recurrence grows with their number: 36 units in the last place at
cL² = 10⁻³ and 268 at 10⁻⁴ (ADR 0038). A box much smaller than the thermal wavelength is
the regime of the momentum form of the sum, which no run uses.

The ring-lattice runs of the thesis (Ch. 5: N = 20, M = 200, β = 5, λ = 1/π², L = 8 for the
lattice of norm 25 and L = 10 for norm 65) do evaluate the image sum, because `Reshape`
tunes its window to between 49 and 171 links there. The probability that a bridge
coordinate takes another image stays below 10⁻¹¹, and runs with and without the image sum
agree within the statistical error (#54). Neither box is a multiple of the lattice period,
and `System` rejects both (ADR 0023).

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
- *Pair part.* Pairs with one particle in C and one outside change, and so do the
  potentials of the beads of C. In exact arithmetic every pair link with both particles in
  C is unchanged, for the same reason as the kinetic part. In floating point it is not: the
  shifted and wrapped positions reproduce each separation within C only up to a few units
  in the last place of L. For a smooth pair action that changes u by a rounding error. At a
  step of u it does not: at the hard core u goes from a finite value to -∞, and at the edge
  of a tabulated propagator it goes from its last table value to 0 (ADR 0017). The move
  therefore evaluates these links too, on the wrapped trial positions it will store.

So

    A = min(1, exp(-τ Σ_{p∈C,j} ΔV(r_{p,j}) + Σ_{p∈C, q∉C, j} Δu_{pq,j} + Σ_{p<q ∈ C, j} Δu_{pq,j}))

with Δu the trial action minus the cached one. The last sum is the term the thesis (section
"Center-of-mass update") sets to zero. It is a rounding error except where it crosses a
step, and there a -∞ term makes the proposal impossible. On acceptance the cache takes
exactly the trial values that entered A, so it stays equal, bit for bit, to the action of
the stored positions.

**In the G sector** (§12) `next` is still a bijection, so the cycle C of a particle is
defined as in Z, and the open worldline is part of one cycle. The weight of a G configuration
is the product of §1 over the present beads and links. A translation does not change which
beads and links are present, because the worm (head particle, head slice, gap) is
unchanged. The proposal is the same symmetric one, so

    A = min(1, exp(-τ Σ_{present beads of C} ΔV + Σ_{p∈C, q≠p, j: both links present} Δu_{pq,j}))

where the pairs within C are counted once.

The absent beads of the gap move with their worldline. They carry no weight, but their stored
positions and potentials stay consistent, so the bookkeeping of the cache is the same in both
sectors; the cached pair action of a pair with an absent link is held at zero, so a sum over
the cache that reads it (`cached_window_action`) adds an exact zero.

**Validated by** `test/moves/detailed_balance.jl` ("Displace" dominating the chain, alone and
beside the worm moves, against the exact finite-M energy, ⟨r₁₂²⟩ and P(G)); counting the
potential of the absent beads moves P(G) by 30σ, and the pair action of absent links
⟨r₁₂²⟩ by 6σ to 9σ. `test/moves/displace_cycle_steps.jl` tests the pairs within C; without
the last sum of A the move accepts configurations of zero weight.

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

**In the G sector** a window is reshaped only if its m links are all present
(`window_present`); otherwise the move does nothing. The weight of a G configuration is the
product of §1 over the present beads and links, so for such a window the ratio above is
unchanged. The move does not change the worm, so the same windows are refused in X and X′
and the selection probabilities still cancel.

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

Two members p and q of a cycle that `Displace` shifts (§4) keep their separations up to the
rounding of the shift: for a shift of at most s per coordinate, `wrap(x + δ, L)` moves each
coordinate by at most 1.5 units in the last place of L + s away from x + δ (half a unit for
x + δ, half for the subtracted period, after which the difference is exact, half for the
period added back), so the distance of two shifted beads changes by at most 3√d of them. The
move skips the pair when the bounds place it beyond R plus 4√d units in the last place of
L + s, a bound that holds for every step, also one above L/2 before tuning clamps it. Every link of the pair then starts beyond R before and after the shift, so
the trial action and the cached one are both exactly zero.

A pair sum also stops at its first term of `-Inf` (a hard-core overlap, or a link the pair
propagator gives zero weight). The proposal then has π(X′) = 0 whatever the remaining terms
are, so it is rejected exactly as with the full sum, and the Metropolis test still draws its
random number, which keeps the random-draw order (ADR 0033).

**Validated by** `test/moves/pruning.jl` (identical chains with and without pruning) and
`test/moves/moves.jl` ("Hard core is never violated", a dense gas with the largest hard core
the contact interaction accepts, canonical and worm moves).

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

For `HarmonicInteraction`, u = -τ(U(r) + U(r′))/2 with U = κr²/2, so ∂_τ u = -(κ/2)(rr + rr′)/2,
as in the code.

**Validated by** every scenario test (exact finite-M energies); the image average by
`test/scenarios/free_bosons_periodic.jl` ("Links that reach across the box").

## 9. Virial energy (`VirialEnergy`)

Let S = -ln π with a primitive pair potential if there is one. Take the identity

    Σ_{p,j} ∫ ∂/∂r_{p,j} · (r_{p,j} e^{-S}) dX = 0

over the box. It holds when the density vanishes at the faces of the box; otherwise the
integral is the boundary term L n(±L/2) of each face, which enters the energy divided by 2τ.
A confining potential (`is_confining`) is necessary for this and not sufficient: the cloud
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
every link enters in the same way for any `next`. For a primitive pair potential,
`pair_virial(U, rr)` returns U + r·∇U/2; for κr²/2 that is κr².

An exact pair propagator contributes per relative link instead. Let
`u = ln(ρ_rel/ρ₀_rel)`. Its endpoint-scale derivative is
`(r·∇ᵣ + r′·∇ᵣ′)u`. The scale derivative of the pair part of S is its negative, so
substituting it into the same integration-by-parts identity gives the link contribution

    -∂τ u - (r·∇ᵣ + r′·∇ᵣ′)u/(2τ).

This depends on both endpoints and on the time step. It is exposed separately as
`pair_action_virial(U, rr, rr′, dd, τ, λ)`, rather than overloading the slice-local
`pair_virial(U, rr)`.

For the Lieb-Liniger action, endpoint scaling transforms its dimensionless variables as
`τ → τ/(scale)²` and `g → scale·g`. Thus the endpoint-scale derivative is
`-2τ ∂τu + g ∂g u`, and the link term reduces to `-g ∂g u/(2τ)`. With `w`, `q`, `h` and E
as defined in §18, and F = ρ_rel/ρ₀_rel, the code evaluates
`-g ∂g u/(2τ) = E w(q - 2wh)/(2τF)` without differencing.

For hard rods of length `a`, endpoint scaling corresponds to `τ → τ/(scale)²` and rod length
`a → a/scale`. The link term is `a ∂a u/(2τ)`. For a link on one side of the core,
`u = ln(1 - exp(-b))` with `b = (r-a)(r′-a)/σ`, so the contribution is
`-a(r+r′-2a)/(2τσ (exp(b)-1))`; it is zero for the point hard core `a = 0`.

**Validated by** the harmonic scenario tests, `test/scenarios/coarse_links_interacting.jl`
(coarse links on a ring, where the estimator without the image term reads 0.498 against the
exact 0.350), `test/system/interface.jl` (finite differences of `virial` and `pair_virial`),
and `test/scenarios/lieb_liniger_pair.jl` (the exact finite-M energy for contact and hard-rod
propagators).

### 9.1 Centroid virial energy (`CentroidVirialEnergy`)

`VirialEnergy` scales every bead coordinate `r_{p,j}` around the origin, which requires a
confining potential whose density vanishes at the faces of the box. In a periodic box
(`NoPotential` or `OpticalLattice`), scaling `r_{p,j}` crosses the periodic boundary and
introduces a pressure/boundary term. The centroid virial estimator instead scales only the
internal fluctuations of each permutation cycle around its unwrapped Brownian-bridge centroid,
keeping the anchor bead and winding vector fixed.

Decompose the permutation `next` into its `K` disjoint cycles `C = 1, ..., K`, where cycle
`C` contains `l_C` particles and `L_C = l_C M` beads indexed sequentially `k = 0, ..., L_C - 1`.
When single-link periodic images have negligible weight (`L >= 8 sqrt(2 lambda tau)`), each
cycle unwraps uniquely along its minimum-image links `Delta_m = min_image(r_{m+1} - r_m, L)`:

    R_0 = r_0,    R_k = R_0 + sum_{m=0}^{k-1} Delta_m,    R_{L_C} - R_0 = W_C L,

with integer winding vector `W_C in Z^d`. Change variables from `(r_0, ..., r_{L_C-1})` and
link images to the periodic anchor `r_0 in [-L/2, L/2)^d`, winding `W_C in Z^d`, and
unconstrained displacements `y_k = R_k - R_0 in R^d` (`k = 1, ..., L_C - 1`, `y_0 = 0`,
`y_{L_C} = W_C L`). The Jacobian is 1 and the domain of `(y_1, ..., y_{L_C-1})` is all of
`R^{d(L_C - 1)}`, so integration by parts has zero boundary terms even in a periodic box.

Subtract the straight-line winding drift to form the periodic bridge fluctuation
`u_k = y_k - (k / L_C) W_C L` (which satisfies `u_0 = u_{L_C} = 0`), its cycle centroid
`u_bar_C = (1 / L_C) sum_{k=0}^{L_C - 1} u_k`, and the bead deviation

    deltaR_k = u_k - u_bar_C.

Notice that `deltaR_k` is independent of `r_0` and cyclically invariant along the cycle
even when `W_C != 0`: shifting the starting bead adds a constant to `u_k` that cancels
in `u_k - u_bar_C`. Under the infinitesimal flow `R_k -> R_k + eps * deltaR_k`:

- `r_0 -> r_0 - eps * u_bar_C` (zero divergence on the periodic torus),
- `y_k -> y_k + eps * u_k` for `k = 1, ..., L_C - 1`, whose divergence is `d(L_C - 1)`.
- For every link `m = 0, ..., L_C - 1`, `deltaR_{m+1} - deltaR_m = u_{m+1} - u_m`, so the
  kinetic derivative is

      sum_{k=0}^{L_C - 1} deltaR_k . grad_{R_k} S_{kin, C}
          = (1 / 2 lambda tau) [ sum_{m=0}^{L_C - 1} (R_{m+1} - R_m)^2 - |W_C L|^2 / L_C ],

  because the cross term `(W_C L / L_C) . sum_m (u_{m+1} - u_m) = 0`.

Summing over all `K` cycles (`sum_C L_C = N M`) and substituting into `ThermodynamicEnergy`
(§8) cancels `dN/(2 tau) - sum |Delta|^2 / (4 lambda tau^2 M)` completely and yields

    E = < dK / (2 beta) - sum_{C=1}^K |W_C L|^2 / (4 lambda beta^2 l_C)
          + (1/M) sum_{p,j} [V(r_{p,j}) + deltaR_{p,j} . grad V(r_{p,j}) / 2]
          + (1/M) sum_{j, p<q} [U(r_{pq,j}) + (deltaR_{p,j} - deltaR_{q,j}) . grad U(r_{pq,j}) / 2] >.

Because the kinetic term depends only on `K` and `W_C`, the `O(M)` kinetic variance of
`ThermodynamicEnergy` is eliminated. Under `TakahashiImada` (§17), replacing `x` by
`deltaR` in the scaling derivative gives the bead term
`V + (tau^2 lambda / 4)|grad V|^2 + deltaR . grad V / 2 + (tau^2 lambda / 12) deltaR . H_V grad V`,
and with coupled pair forces the slice term
`(tau^2 lambda / 12) [3 sum_p |F_p|^2 + sum_p deltaR_p . H_V(x_p) F_p + sum_{p<q} (deltaR_p - deltaR_q) . H_U(r_pq) (F_p - F_q)]`,
where for a radial pair potential `U(r)` with `g_1 = U'(r)/r = pair_gradient` and
`g_2 = U''(r) = pair_hessian`,
`DeltaR . H_U(r) DeltaF = g_1 (DeltaR . DeltaF) + (g_2 - g_1) (DeltaR . r)(DeltaF . r) / r^2`.

**Shifted-force cutoff for primitive pair potentials (`CutoffMode.ShiftedForce`).**
The virial and centroid virial derivations integrate by parts on `exp(-tau U(r))`. A hard
truncation `U(r) = V(r) Theta(rmax - r)` (`CutoffMode.Hard`) has a step discontinuity of size
`-V(rmax)` at `r = rmax`, whose distributional derivative carries a Dirac-delta impulse
`-V(rmax) delta(r - rmax)` that a naive pointwise `V'(r)` omits. For bulk 4He with the Aziz
potential at `rmax = L/2`, that omitted boundary impulse biases the virial energy by roughly
3.9 K per particle.

With `CutoffMode.ShiftedForce`, the truncated potential is instead

    V_sf(r) = V(r) - V(rmax) - (r - rmax) V'(rmax)   (r < rmax),    0   (r >= rmax),

with radial derivative

    V'_sf(r) = V'(r) - V'(rmax)                      (r < rmax),    0   (r >= rmax),

and second radial derivative `V''_sf(r) = V''(r)` for `r < rmax` and `0` beyond. Both `V_sf`
and `V'_sf` vanish continuously at `r = rmax`, so `V_sf` is `C^1` across the cutoff and the
integration by parts has zero boundary impulse under `Primitive`. Under `TakahashiImada`, the
total force `F_p = grad V(x_p) + sum_{q != p} grad V_sf(r_pq)` is continuous (`C^0`) and
piecewise `C^1` across `r = rmax`, so `|F_p|^2` is also continuous and has no Dirac-delta
contribution in its scaling derivative. The pair virial is
`pair_virial(U, r^2) = V_sf(r) + r V'_sf(r) / 2`, the gradient factor is
`pair_gradient(U, r^2) = V'_sf(r) / r`, and the Hessian factor is
`pair_hessian(U, r^2) = V''_sf(r)`.

**Exact pair-product propagators (`ContactPropagator` and `PairPotentialPropagator`).**
For a general rotation-invariant pair-product action
`S_pair = -sum_{p<q} sum_{j=1}^M u(r_{pq,j}, r_{pq,j+1}; tau)`,
where `r = r_{pq,j}` and `r' = r_{pq,j+1}` are the endpoints of the relative link `(j -> j+1)`
(with `(p', j') = successor(s, p, j)` and `(q', j') = successor(s, q, j)`), the centroid flow
`R_{p,j} -> R_{p,j} + eps * deltaR_{p,j}` preserves the cycle winding vector `W_C L` and is
periodic along each cycle (`deltaR_{L_C} = deltaR_0`), so the relative link endpoints shift by
`delta r = deltaR_{p,j} - deltaR_{q,j}` and `delta r' = deltaR_{p',j'} - deltaR_{q',j'}`.
The scaling derivative of `S_pair` is therefore

    dS_pair/d(alpha)|_{alpha=1} = -sum_{p<q} sum_{j=1}^M [ grad_r u . delta r + grad_{r'} u . delta r' ],

and substituting into `ThermodynamicEnergy` (whose pair term is `-(1/M) sum du/dtau`) gives
the exact finite-M link contribution to `CentroidVirialEnergy`:

    -du/dtau - (grad_r u . delta r + grad_{r'} u . delta r') / (2 tau).

Because `u` depends only on the three rotation invariants `rr = |r|^2`, `rr' = |r'|^2`, and
`s = r . r' = (rr + rr' - dd)/2`, its spatial gradients decompose into three scalar
coefficients `(A, B, C)` returned by `pair_action_gradients(U, rr, rr', dd, tau, lambda)`:

    grad_r u = A r + C r',    grad_{r'} u = B r' + C r,

so that `grad_r u . delta r + grad_{r'} u . delta r' = A (r . delta r) + B (r' . delta r') + C (r' . delta r + r . delta r')`
in any dimension without allocating vectors. Under uniform scaling (`delta r = r`, `delta r' = r'`),
this reduces directly to the `VirialEnergy` link term
`pair_action_virial = -du/dtau - (A rr + B rr' + C (rr + rr' - dd)) / (2 tau)`.

- **`ContactPropagator` (2D):** `u = ln(1 + R(r, r') E)` with `E = exp(-((r + r')^2 - dd)/(4 sigma))`
  and `R(r, r')` bilinearly interpolated on the uniform radial grid. Because bilinear
  interpolation is `C^0` and piecewise smooth, differentiating the interpolant analytically
  gives exact partial derivatives `dR/dr`, `dR/dr'` with zero cell-boundary impulses, and
  `g_r = (dR/dr - (r + r') R / (2 sigma)) E / (r F)`, `g_{r'} = (dR/dr' - (r + r') R / (2 sigma)) E / (r' F)`,
  `g_d = R E / (2 sigma F)` with `F = 1 + R E`, yielding `A = g_r + g_d`, `B = g_{r'} + g_d`,
  `C = -g_d`.
- **`PairPotentialPropagator` (1D, 2D, 3D):** `u = v(eta, r, r') + ln W((r - a)(r' - a)/sigma)`
  with `v` interpolated by 4-point cubic Lagrange polynomials (`C^0`, piecewise `C^inf`) in
  `r`, `r'`, and `eta = sin(theta/2) = sqrt((dd - (r - r')^2)/(4 r r'))`, and hard-core wall
  factor `W(x) = 1 - exp(-x)` (when `a > 0`). Analytical differentiation of the cubic stencil
  weights and of `ln W(x)` (using `d/dx ln W(x) = exp(-x)/(1 - exp(-x))`) yields exact
  `du/dr`, `du/dr'`, and `du/d(eta)`. Since `cos(theta) = 1 - 2 eta^2`,
  `C = -(du/d(eta)) / (4 r r' eta)`, `A = (du/dr + (du/d(eta)) cos(theta) / (4 r eta)) / r`,
  and `B = (du/dr' + (du/d(eta)) cos(theta) / (4 r' eta)) / r'` (with `C = 0` in 1D or at
  exact collinearity `eta = 0`). Because `eta` is scale-invariant, `VirialEnergy` simplifies
  to `-du/dtau - (r du/dr + r' du/dr') / (2 tau)`.
- **Outer cutoff boundary (`r = rmax`, `r' = rmax`):** `pair_action` vanishes identically
  beyond `rmax`. Any nonzero step jump at `r = rmax` or `r' = rmax` carries a Dirac-delta
  boundary impulse omitted by pointwise differentiation (for bulk 4He with hard-cut
  `AzizPotential` at `rmax = 3.5 A`, this biases `CentroidVirialEnergy` by ~5 sigma).
  Both `VirialEnergy` and `CentroidVirialEnergy` enforce at construction that the weighted
  boundary discontinuity at `rmax` is below `1e-3`. For `PairPotentialInteraction`,
  `cutoff = CutoffMode.ShiftedForce` applies the `C^1` shifted-force potential `V_sf` in the
  squaring start factors and multiplies the resulting `action` and `derivative` tables by a
  `tau`-independent symmetric `C^2` quintic window `w(r) w(r')` over the outer 15% of
  `[a, rmax]` with `w(rmax) = 0`, guaranteeing `C^0` continuity across `rmax` and exact
  `d/dtau [w(r) w(r') v] = w(r) w(r') dv/dtau`.

- **Windowed centroid virial (`CentroidVirialEnergy(s; window = W)`):** On long bosonic
  exchange cycles of `l_C` particles (`L_C = l_C M` beads), the full-cycle deviation
  `δR_{p,j} = u_{p,j} - ū_C` spans the macroscopic cycle extent `~ √(l_C) λ_th`, which can
  inflate `δR · ∇V` variance in strongly interacting liquids such as superfluid ⁴He. For
  any integer window `1 ≤ W ≤ M`, define instead the translation-invariant `W`-slice
  windowed deviation along the unwrapped cycle (following permutations):

      δR_{k}^{(W)} = R_k - (1/W) Σ_{m=0}^{W-1} R_{k+m}.

  Because `W ≤ M ≤ L_C`, the `W` beads `R_k, ..., R_{k+W-1}` are always distinct, so
  `∇_{R_k} · δR_k^{(W)} = d(1 - 1/W)` and summing over all `N M` beads gives

      dN/(2τ) - (1/(2β)) Σ_k ∇_{R_k} · δR_k^{(W)} = dN/(2Wτ).

  With link vectors `v_k = R_{k+1} - R_k` (minimum-image links, valid for `L ≥ 8√(2λτ)`),
  the difference along the cycle is `δR_{k+1}^{(W)} - δR_k^{(W)} = v_k - (R_{k+W} - R_k)/W`.
  Integrating the kinetic action `S_kin = Σ_k |v_k|²/(4λτ)` by parts cancels the `O(1/τ)`
  thermodynamic kinetic sum `Σ_k |v_k|²` identically and yields

      E_cv^{(W)} = dN/(2Wτ) - Σ_k (R_{k+W} - R_k)·v_k / (4λWτ²M)
                   + (1/(2β)) Σ_k δR_k^{(W)} · ∇_{R_k} S_pot + (1/M) Σ ∂_τ U.

  Because the potential, `TakahashiImada`, coupled-force, Ewald, and exact pair-propagator
  gradient terms depend only on `δR_k`, they reuse the exact same formulas as `window = 0`.
  At `W = 1`, `δR_k^{(1)} = 0` and `R_{k+1} - R_k = v_k`, reducing identically to the
  single-image `ThermodynamicEnergy`; at `W = M`, the reference is a per-particle `M`-slice
  centroid even inside multi-particle exchange cycles. Computing `δR_k^{(W)}` with a
  two-cursor sliding window along each cycle takes `O(N M)` time independent of `W` and
  zero extra storage.

**Validated by** `test/observables/centroid_virial.jl` (exact finite-M energies for periodic
free bosons with winding and permutations, winding ring, trapped interacting bosons under
`Primitive` and `TakahashiImada`, periodic `OpticalLattice` under `Primitive` and
`TakahashiImada`, 3D bulk 4He with shifted-force `AzizPotential` at `M = 20, 40, 80` under
`Primitive` and `TakahashiImada`, `cache_pairs = true` vs `false` equivalence, grand-canonical
ensemble with `N = 0`, and replica pooling), `test/observables/windowed_centroid_virial.jl`
(exact finite-M unbiasedness at `window = 1`, intermediate `W`, `window = M`, and `window = 0`
across `Primitive`, `TakahashiImada`, periodic winding, `GrandCanonical`, `ContactInteraction`,
and `KernelEx(CPU())`), `test/observables/propagator_virial.jl` (finite-difference
gradient checks, boundary discontinuity checks, and exact finite-M agreement for 2D
`ContactPropagator`, 3D `HardCorePotential`, and 3D bulk 4He `AzizPotential` under
`PairPotentialPropagator`), and `test/system/interface.jl` (finite-difference checks of
`pair_virial`, `pair_action_virial`, `pair_action_gradients`, `pair_gradient`, and `pair_hessian`).

## 10. Contact propagator

The relative coordinate of two particles diffuses with constant 2λ, so

    ρ₀_rel(r, r′; τ) = exp(-dd/(4σ))/(4πσ),   σ = 2λτ, in two dimensions

and the contact interaction adds the s-wave scattering correction T(r, r′; σ), which depends
on the radii r = |r| and r′ = |r′| only. The pair action is u = ln(1 + T/ρ₀_rel).

**Table form.** T/ρ₀_rel = 4πσ T exp(dd/(4σ)) grows with dd at fixed radii, while T is a
quadrature result with absolute error ε_T = 10⁻⁴ rtol/(4πσ) (`scattering_correction`). Formed
in this order, the ratio carries the error ε_T 4πσ exp(dd/(4σ)): with rtol = 10⁻⁸, σ = 0.1 and
dd = 23.5 that is e⁵⁹ · 10⁻¹², and the code returned u = +27.9 for a repulsive coupling.
A link of that length is proposed when a worm of one link closes (§12). The geometry bounds
dd: the relative link joins two points at radii r and r′, so dd ≤ s with s = (r + r′)². The
table therefore holds

    R(r, r′) = 4πσ exp(s/(4σ)) T(r, r′; σ),    T/ρ₀_rel = R exp(-(s - dd)/(4σ))

which is the ratio for the link through the origin, and the exponential is at most 1 for
every link. Two properties follow. The table error is never amplified by the link length.
And R is a slowly varying function (it changes by a factor 5 between r = r′ = 0.05 and 1 at
g0 = 1, σ = 0.1, where T changes by 10⁵), so bilinear interpolation of R is more accurate than
interpolation of T: against direct quadrature at random ordinary links, the mean error of
e^u falls by factors between 1.4 and 4 on the grids of the tests and workloads.

**Unresolved entries.** R inherits the error ε_T 4πσ exp(s/(4σ)) = 10⁻⁴ rtol exp(s/(4σ)).
Entries with s > s_max = 2σ ln(10⁴/rtol) are set to zero, so that every kept entry has an
error below √(10⁻⁴ rtol) in T/ρ₀_rel, and so below √(10⁻⁴ rtol)/(4πσ) in the propagator. A
dropped entry misses the propagator term |T| = |R| exp(-s/(4σ))/(4πσ), at most
|R| √(10⁻⁴ rtol)/(4πσ), whatever dd. Within one grid cell of s_max the interpolation mixes kept
and dropped entries, which moves the bound to exp(-s_b/(4σ)) with s_b = (√s_max - 2Δr)². Both
errors are of order √(10⁻⁴ rtol) times the peak 1/(4πσ) of the free propagator, 10⁻⁶ for the
default rtol. The function is the same for every move and both directions of a move, so
detailed balance holds for the tabulated π exactly; the cutoff is an error of the pair-product
approximation, not of the sampling.

**Bound.** For the couplings tested every kept R is negative, so u ≤ 0 for every link, as
for a repulsive interaction (`test/system/interactions.jl` checks this over the whole range
(r - r′)² ≤ dd ≤ (r + r′)²).

**Derivative.** With E = exp(-(s - dd)/(4σ)) and ∂R/∂σ tabulated at fixed radii,

    ∂R/∂σ = 4π exp(s/(4σ)) (∂_σT σ + T (1 - s/(4σ)))
    ∂(T/ρ₀_rel)/∂σ = (∂R/∂σ + R (s - dd)/(4σ²)) E
    ∂_τ u = 2λ ∂(T/ρ₀_rel)/∂σ / (1 + R E)

This is `pair_action_derivative(::ContactPropagator)`.

**Negative weights.** The upper-branch propagator ρ₀_rel + T is not positive everywhere. At
fixed radii it is negative for the links with c (1 - cos φ) < ln(-R), where φ is the angle
between r and -r′ and c = r r′/(2σ), which exist when R < -1. These are links that pass
close to the hard core, and `pair_action` gives them zero weight (u = -Inf). The sampled
distribution is then not the upper-branch one, only close to it: below the guard the results
carry a small bias, not none. The weight dropped in this way, relative to the scattering
correction,

    κ = ∫∫ r dr r′ dr′ ∫dθ (ρ₀_rel + T)₋ / ∫∫ r dr r′ dr′ 2π |T|,   a ≤ r, r′ ≤ a + 7√σ

is computed before the table is built (`negative_weight_fraction`), and `prepare_interaction`
throws an `ArgumentError` for κ > 0.05. The integral runs on a radial grid of its own,
r = a + 7√σ u² with 48 midpoints in u, dense near the core where the negative weight lies;
the omitted radii carry a weight below 10⁻⁵, and doubling the points changes κ by less than
10⁻³ of itself. In units of √σ the integrand depends on a only through a/√σ, and so does κ,
whatever `rmax` and `ngrid` of the table:

| a/√σ | 0.026 | 0.068 | 0.14 | 0.19 | 0.25 | 0.30 | 0.36 | 0.37 | 0.40 | 0.55 | 0.61 | 0.93 | 2.0 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| κ | 3·10⁻⁶ | 6·10⁻⁵ | 9·10⁻⁴ | 0.003 | 0.009 | 0.022 | 0.046 | 0.051 | 0.065 | 0.14 | 0.16 | 0.30 | 0.55 |

κ grows as τ shrinks at fixed a: the zero-range propagator needs a ≪ √(2λτ) as well as
a ≪ ℓ. The thesis ring-lattice runs (g = 2, τ = 0.025, λ = 1/π², so σ = 0.0051) sit at
a/√σ = 0.61, κ = 0.16, and are rejected; the example at g = 1 sits at a/√σ = 0.026.

κ is a heuristic, not a bound on the bias. The exact finite-τ check is the s-wave channel of
the trapped pair: the transfer matrix of the relative coordinate with the tabulated pair
propagator and the primitive trap action, against the Busch levels
(`test/system/contact_propagator.jl`). At σ = 0.05, with the trap's own Trotter shift below
1.3·10⁻⁴:

| a/√σ (κ) | 0.008 (0) | 0.19 (0.003) | 0.30 (0.022) | 0.36 (0.046) |
|---|---|---|---|---|
| E₀ - E₀^exact | -1·10⁻⁵ | +5.6·10⁻⁴ | 0 | -2.3·10⁻³ |
| E₁ - E₁^exact | -1.3·10⁻⁴ | +6.5·10⁻⁴ | +6·10⁻⁵ | -2.9·10⁻³ |

with E₀ ≈ 1.3. The shift is not monotonic in κ, since the hard core raises the levels and the
zero weight lowers them, and it stays at 0.2 % up to the limit. The pair propagator itself
is affected more. The semigroup ∫d²z ρ(x, z; σ) ρ(z, y; σ) = ρ(x, y; 2σ) of the upper branch
holds to 10⁻⁵ for the signed propagator. With zero weight where it is negative, at
a/√σ = 0.36, σ = 0.05 and x = (0.15, 0), y = (-0.1, 0.12), the convolution is 0.031 against
ρ(x, y; 2σ) = 0.014, where the free propagator is 0.66: a factor 2 for a pair that meets near
contact. The level shifts stay at 0.2 % up to the limit, while observables of the pair at
separations below √σ carry errors of order one near it. The limit 0.05 is kept on this
evidence: the level shift does not grow with κ below it, and g0 = 4 at σ = 0.05 (κ = 0.30)
overestimates exchange. A run that measures contact quantities needs κ well below the limit.

**Interpolation near the core.** The first cell of the table, from a to a + Δr, holds the
logarithmic variation of T near the core, which bilinear interpolation does not resolve.
Against direct quadrature over random links with radii below 1 (g0 = 1, σ = 0.1, rmax = 3),
in units of the free peak:

| ngrid | one radius in the first cell | both outside | both above √σ/2 |
|---|---|---|---|
| 32 | 0.21 | 0.011 | |
| 200 | 0.07 | 0.004 | < 10⁻⁴ |

The links with one radius in the first cell are a fraction of order Δr/√σ of the close pairs.
A finer grid near the core would remove the error; it is a limit of the table, not of the
sampling.

**Validity range.** Against the exact trapped pair (Busch spectrum, `test/helpers/contact.jl`)
at σ = 0.05, with ℓ = √2 the relative oscillator length: for a/ℓ ≤ 0.03 (g0 ≤ 2) energy and
exchange agree with the exact result; at a/ℓ = 0.15 (g0 = 4) exchange is overestimated; at
a/ℓ = 0.32 (g0 = 8) the exact Tr(P e^{-βH}) of the upper branch is negative, so no
path-integral weight can represent it. The thesis runs at g0 = 20 (a ≈ 0.73) lie outside
zero-range validity.

**Periodic box.** The table describes one relative link, of displacement D = Δ₁ - Δ₂ from the
end nearer to contact at its minimum image (`link_geometry`, §1). `System` requires
rmax < L/2, so the minimum image of a pair inside the range is unique. Where D differs from
the difference r′ - r of the minimum images on the two slices, the other end lies a box
length from its minimum image, beyond L/2 > rmax, so the link is free, as a pair that moves
apart past the antipode should be. A bead inside the core is the nearer end, read at its
minimum image, so the overlap is always seen.

**Validated by** `test/system/contact_propagator.jl` (the table against independent quadrature,
and the trapped s-wave levels at finite τ), `test/system/interactions.jl` (u ≤ 0, the stretched
link, the derivative, the negative-weight limit and the range),
`test/moves/worm_stretched_links.jl` and the contact scenario tests.

## 11. Exact references

The scenario tests compare with the exact finite-M ring polymer: Gaussian normal modes with
periodic angles for a closed ring and antiperiodic angles for the exchanged relative
coordinate (`test/helpers/references.jl`).

**Validated by** `test/scenarios/reference_energies.jl`. The mode sum equals the direct
ring-polymer determinant and reaches the continuum results as M → ∞.

A potential without a closed form has the transfer matrix as its reference
(`test/helpers/transfer_matrix.jl`). One closed path has Z_M = Tr T^M with
T(x, y) = e^{-τV(x)/2} ρ_T(x, y; τ) e^{-τV(y)/2} and ρ_T the free propagator of one link on
the torus, summed over its periodic images. On a
regular grid the bead integrals become sums that converge faster than any power of the
spacing for a smooth periodic V, once the spacing is below the link width √(2λτ). The energy
of §8 is -(1/M) ∂_τ ln Z_M = -Tr(T^{M-1} ∂_τT)/Tr T^M, whose kinetic term is the squared link
length averaged over the images, and the bead density is T^M(x, x)/Z_M.
Two particles on a ring are one point (x₁, x₂) of a two-dimensional torus whose potential
is V(x₁) + V(x₂) + U(x₁ - x₂), and for bosons the path may close onto the swapped point, which adds
Tr(S T^M) with S the exchange of the coordinates.

**Validated by** `test/scenarios/transfer_matrix_reference.jl` (harmonic ring polymer, free
ring down to four beads, grid convergence, classical limit). It is the reference of the
optical-lattice and harmonic-pair ring scenarios.

## 12. Canonical worm algorithm

The thesis (sections "Worm algorithm" and "Worms algorithm in the Canonical ensemble")
extends the configuration space by open worldlines. Sections 12.1 to 12.6 treat the
canonical variant: N is fixed and the worm moves are Open/Close, Advance/Recede and the worm
Permute. The grand-canonical variant adds Insert/Remove and the chemical potential (§12.8),
and steps of Advance/Recede by a whole worldline (§12.10).

**Extended target.** A G-sector configuration Y = (r, P, h, g) is a Z configuration with a
worm: head bead h = (p_h, j_h) and gap 1 ≤ g ≤ m̄, with m̄ ≤ M - 1 the largest gap of
`OpenClose`. The g links that follow h along the
chain, and the g - 1 beads between them, are absent; the tail t is the bead g links after
h. Absent beads keep their storage (`worm_state`), so N and the shape of r never change. The
weight of Y is the product of §1 over the present beads and links only:

    π(Y) ∝ C · Π_{present links} ρ₀ · Π_{present beads} e^{-τV} · Π_{present link pairs} e^{u}

with a constant C > 0. Any C and any m̄ leave the Z-sector conditional distribution equal to
§1, because Z and G configurations are disjoint and both only say which G configurations
exist and what they weigh. An open worm records its m̄ (`worm_state`), so every move that changes
the gap sees the same limit. Observables of closed configurations are therefore measured in
the Z sector only (`measure!` skips their samples in G), and for them C only controls how
long the chain stays in G. The G-sector estimators of §12.7 divide by C, which makes the
ratio of the two sectors a physical quantity. The code writes

    C = w (4πλm̄τ)^{-d/2} / (N M m̄)

with the dimensionless sector weight w of `OpenClose` and m̄ its largest gap. A potential
factor e^{-τV} per present bead is a choice of the G weight; it leaves the Z sector exact
and gives the same per-bead bookkeeping as the potential cache.

Because g ≤ m̄ < M the absent links lie on distinct slices, at chain positions j_h .. j_h + g - 1
from the head particle: on p_h, and past slice M on next[p_h] (`link_present`). Every pair
sum skips absent links, so a pair term counts only when both links are present.

**Pairing of moves.** Each complementary pair is one move: `OpenClose` opens in Z and closes
in G, `AdvanceRecede` advances or recedes with probability 1/2 each. The move is then picked
with the same probability in both directions and its selection weight cancels. Moves that do
not act in the current sector are skipped (the identity kernel), so the mixture of §2 still
satisfies detailed balance. `Permute` acts in Z only, `AdvanceRecede` and `Swap` in G only,
and `OpenClose`, `Displace` (§4) and `Reshape` (§5) in both.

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

The move picks an end of the worm, head or tail, and a direction, advance or recede, each
with probability 1/2, and k uniform in 1..K with K = min(slices, m̄ - 1).

**Advance** by k links, allowed if k < g. At the head, append a free random walk of k steps
of variance 2λτ (`free_walk!`); the k new beads fill the first k absent beads. Its density is
Π_{new links} ρ₀(τ), which equals the thesis's head drawn from ρ₀(h, ·; kτ) followed by a
bridge. At the tail the same walk starts at the tail and runs backwards in imaginary time,
filling the last k absent beads; ρ₀ is symmetric in its end points, so the density is the
same product over the new links.

**Recede** by k, allowed if g + k ≤ m̄. At the head, remove the last k links and beads; the
new head is the bead k links before the old one (on the predecessor of p_h past slice 1). At
the tail, remove the tail and the k - 1 beads after it with their k links; the new tail is
the bead k links after the old one.

The constraints are each other's inverse at either end: advancing by k from gap g gives gap
g - k ≥ 1, from which receding by k needs g ≤ m̄; receding by k from g gives g + k, from which
advancing by k needs k < g + k. K depends on the state only through m̄, which no move of an
open worm changes. Every (end, direction, k) is picked with probability (1/4)(1/K), and

    A_advance = min(1, e^{-τΣV_new + Σu_new}),     A_recede = min(1, e^{τΣV_removed - Σu_removed})

because the walk density cancels the kinetic weight of the new links. In the thesis the two
also carry e^{±kτμ}, which is one at μ = 0. The thesis moves the head only; the tail moves
are its mirror image in imaginary time.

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

### 12.4 Mixing, the largest gap, the sector weight, and the thesis bias

A worm closes when its two ends are within a thermal distance √(4λgτ) of each other and the
regrown beads are accepted. Three properties of the G sector decide how long that takes.

**A short stub leaves the cloud.** A worm with gap g keeps M - g links. In a confining
potential its position is held by e^{-τΣV} over its M - g + 1 beads only, against e^{-βV̄} for a
closed worldline. At g = M - 1 two beads remain, which spread over a region where τV ≈ 1,
far wider than the thermal cloud where βV ≈ 1. Closing from there regrows a whole worldline
at a potential the Z sector almost never visits, so it is refused, and the weight of these
configurations grows with M. With m̄ = M - 1 and a tail that does not move, in the trap
(four bosons with a harmonic pair interaction, β = 2, M = 16), the mean stay in G rises from
8 steps for a tail within 0.5 of the centre to 10³ steps for a tail between 2.5 and 3, and
single stays of 2·10⁴ to 4·10⁴ steps occur. The largest gap m̄ bounds the stub from below: every worm keeps M - m̄ links.

**Both ends move.** In G the head moves by `AdvanceRecede` and `Swap`. A tail that could
not move would have to be found again by the head, wherever `Swap` has taken it. With
`AdvanceRecede` acting at the tail as well, the gap travels along the worldline in both
directions.

**The rest of the configuration keeps relaxing.** `Reshape` acts on every window away from
the gap and `Displace` on every cycle, in both sectors. Without them the worldlines that
carry the two ends are frozen for as long as the worm is open: a worm opened before the
configuration has thermalised, with its ends on worldlines that are still far apart, then
stays open until the sector weight has fallen by tens of orders of magnitude. `Reshape` alone
relaxes the shape of the worldlines but not the positions of the cycles. For 24 trapped
bosons with a harmonic pair interaction (β = 4, M = 16, 256 chains of 10⁵ thermalisation
steps), `Displace` in G lowered the number of further thermalisations that the chains needed
before their weight settled from 392 to 95, and the cost of the exchange fraction from 2.1 to
1.4; on the other systems of the table below it changed no cost by more than twice its
error.

**Choice of m̄.** Cost in steps, Var(replica mean) × steps over 160 replicas of 2·10⁵ steps
after 10⁵ thermalisation steps, of the energy and of the exchange fraction (the fraction of
particles in cycles of length two or more, `PermutationCycles`), for the default worm set
with the largest gap as a fraction of M, and the longest stay in G over all replicas. Each
cost has a relative error of about 11 %.

| system | M | energy: m̄ = M/4 | M/2 | 3M/4 | M - 1 | exchange: M/4 | M/2 | 3M/4 | M - 1 | longest stay: M/2 | M - 1 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| trap, harmonic pair, N = 4, β = 4 | 16 | 367 | 332 | 283 | 338 | 4.6 | 7.4 | 9.1 | 10.5 | 1195 | 3860 |
| | 64 | 2160 | 1690 | 1910 | 2260 | 6.4 | 5.6 | 9.0 | 14.7 | 1017 | 22070 |
| trap, harmonic pair, N = 24, β = 4 | 16 | 10100 | 10300 | 11000 | 16500 | 1.5 | 1.4 | 2.6 | 3.4 | 2125 | 4829 |
| trap, contact, N = 8, β = 2 | 20 | (a) | 6790 | 5710 | 6430 | 15.1 | 9.9 | 7.8 | 9.6 | 1067 | 15693 |
| | 40 | 22200 | 16300 | 19400 | 14900 | 10.7 | 9.9 | 9.0 | 11.8 | 1581 | 40210 |
| square lattice, N = 16, β = 4, L = 8 | 25 | 14300 | 12800 | 10600 | 7360 | 10.0 | 8.1 | 5.9 | 5.7 | 697 | 258 |
| | 50 | 28800 | 19200 | 17900 | 16900 | 10.7 | 6.4 | 5.8 | 5.2 | 585 | 307 |
| square lattice, N = 36, β = 4, L = 12 | 25 | 89000 | 59600 | 56100 | 52100 | 14.9 | 12.6 | 10.0 | 8.7 | 1719 | 900 |

(a) One chain reached a link whose displacement relative to its partners is about 5 (dd ≈ 25
against 2λτ = 0.1). The tabulated contact pair action gives it ln ρ_pair between +28 and +40
per pair, where a repulsive interaction has ln ρ_pair ≤ 0, because T/ρ₀ is evaluated far
outside the accuracy of T (issue #15); the energy of that chain dominated the variance
(2·10⁶).

In the traps, m̄ = M - 1 costs 1.4 to 2.6 times more for the exchange fraction of the
harmonic systems, the median stay in G grows from 5 steps to 9 (N = 4) and from 13 to 76
(N = 24), and single stays of 1.6·10⁴ to 4·10⁴ steps occur in three of the five rows; the
delocalised stub is the equilibrium of that G sector and not a transient. m̄ = M/4 gains in one entry (exchange at
N = 4, M = 16) and loses in others. On the lattices, whose potential is bounded and leaves no
cloud to escape from, the order reverses: M - 1 has the lowest costs, by factors of 1.1 to
1.7 for the energy and 1.2 to 1.4 for the exchange fraction against M/2, and stays in G
1.9 to 2.7 times shorter. `worm_moves` therefore takes m̄ = M/2 for a `is_confining` potential
and m̄ = M - 1 otherwise.

**Sector weight.** At a fixed weight w the chain samples the G and the Z sector with
P(G)/P(Z) = w r, with r = Z_G/Z_Z the ratio of the sector partition functions at w = 1. The
fraction of the `OpenClose` attempts that find a worm open is P(G), since the move is selected
with the same probability in both sectors. The weight that gives P(G) = G_TARGET = 1/2 is
w* = G_TARGET/(1 - G_TARGET) / r = 1/r, and the tuning estimates r.

*Estimator.* For any weight, E[1_G/w] = r/(1 + wr) and E[1_Z] = 1/(1 + wr), so

    r = E[1_G/w] / E[1_Z]

whatever w is. The tuning therefore counts every Z attempt as 1 and every G attempt as 1/w, with
the w that acted, adds the counts of all attempts of the thermalisation, and takes r̂ = g/z,
the ratio of the two sums. After every window of 100 attempts it sets w = 1/r̂. No window is
singled out, so a stay in a sector that lasts many windows enters as the share of the attempts
that it is.

*Convergence.* Each term 1_G/w - r 1_Z has zero mean in the stationary state of the chain at
the weight that acted, so the sum S_K = Σ (1_G/w - r 1_Z) over K attempts is a sum of terms of
zero mean, whatever the weights were. The weights change after every window by a relative
amount of order 1/K, since one window adds a share 1/K of the sums: the kernels of the chain
vary slowly. The chain is ergodic at every fixed w, uniformly on a compact range of w, so the
law of large numbers of Markov chains with slowly varying kernels (the standard condition of
adaptive Markov chain Monte Carlo is a diminishing change per step) gives S_K/K → 0. With
z/K → P(Z) > 0 this is r̂ → r, and w → w*. The long stays do not enter the argument: they
change the rate at which S_K/K tends to zero, not the limit. The variance of r̂ is that of a
ratio of sums over the regeneration cycles of the chain, one stay in each sector, which begin
when a worm opens. With g_i and z_i the sums over cycle i of the n completed ones, and
r̂ = Σ g_i/Σ z_i,

    var(ln r̂) = Σ (g_i - r̂ z_i)² / (Σ g_i)² ,

and the stays enter through the cycles, so the uncertainty falls with their number whatever
their length. Over 40 seeds of two trapped bosons with a harmonic pair interaction (κ = 200,
β = 1, M = 10) the spread of ln r̂ is 0.23, 0.10 for 2·10⁴ and 8·10⁴ thermalisation steps,
against the mean of this estimate, 0.19 and 0.096; at κ = 2000, where a stay lasts tens of
windows and the 40 seeds are 24, the spread is 0.43 and 0.21 for 2·10⁵ and 8·10⁵ steps against
0.41 and 0.20.

*Two safeguards that leave the limit alone.* First, a sector that the tuning has not left
yet gives z = 0 or g = 0. The estimate then counts at least a fraction 1/4 of the attempts
in each sector, z ≥ a/4 and g ≥ a/(4w) with a the number of attempts. Without the floor a
stay in one sector multiplies w by the number of attempts of every window, about 10² for as long
as it lasts: in 24 trapped bosons with a harmonic pair interaction (β = 4, M = 16) the weight fell
from 1 to 10⁻¹⁹ within the first 50 windows, with the first stay. With it the sums grow as
K^4 over K windows of one stay, a factor 10⁸ for 10² windows, and a first weight off by 10¹² is
left after about 10³ windows. Once both sectors hold their share, which is 1/2 at w*, the floor
does nothing. Second, the attempts of a chain that has not equilibrated at the
weights that acted, a worm opened in the initial configuration, enter the sums with a weight
1/w that the stay does not justify, and one such term outweighs all later windows. The sums
therefore hold the last two epochs only: windows 2^j to 2^(j+1) and the running one, with the
first epoch of 16 windows, so that they forget the first part of the thermalisation once it has
run twice as long. At least half of the windows are in the sums at every moment, and the
limit is unchanged because the weights converge.

*Settling.* At the end of every `thermalise!` the weight is r̂ over the completed cycles of the
sums, which holds no stay that was still going on. The tuning is settled when these cycles number
at least 30 and the uncertainty of ln r̂ is at most 0.3, a factor of 1.35 in w, which leaves
P(G) within 0.08 of its target, 0.3/4. The tuning keeps the weight of its last window, and the
next `thermalise!` resumes from it, so a thermalisation cut into several calls is the same chain
as one call. Otherwise `measure!` refuses to start and says how many cycles are missing. From a
first weight of 10¹² on one trapped particle the criterion needed 1.5·10⁵ steps; from a weight
within a factor 10³ of the tuned one it needs the time of 30 stays in each sector: 4·10⁴ steps
for 24 trapped bosons with a harmonic pair interaction (w ≈ 1.3·10⁻³), 5·10³ to 2·10⁴ for two
bosons at κ = 2 to 200, and 2·10⁵ to 5·10⁵ at κ = 2000.

The target of one half is taken from the same cost measure, with the default m̄ of each
system (160 replicas as above):

| system | M | energy: target 1/3 | 1/2 | 2/3 | 0.8 | exchange: 1/3 | 1/2 | 2/3 | 0.8 |
|---|---|---|---|---|---|---|---|---|---|
| trap, harmonic pair, N = 4, β = 4 | 16 | 345 | 332 | 325 | 449 | 8.1 | 7.4 | 6.9 | 7.2 |
| | 64 | 1940 | 1690 | 1680 | 2670 | 8.2 | 5.6 | 6.1 | 7.9 |
| trap, harmonic pair, N = 24, β = 4 | 16 | 10300 | 10300 | 8090 | 9950 | 2.8 | 1.4 | 1.5 | 1.3 |
| trap, contact, N = 8, β = 2 | 20 | 6820 | 6790 | 7750 | 9160 | 12.1 | 9.9 | 7.5 | 9.3 |
| | 40 | 17100 | 16300 | 22500 | 19200 | 15.3 | 9.9 | 7.7 | 10.1 |
| square lattice, N = 16, β = 4, L = 8 | 25 | 11300 | 7360 | 9810 | 11900 | 9.3 | 5.7 | 5.6 | 6.1 |
| | 50 | 17100 | 16900 | 16900 | 15400 | 7.1 | 5.2 | 4.1 | 5.5 |
| square lattice, N = 36, β = 4, L = 12 | 25 | 53400 | 52100 | 53600 | 46500 | 12.5 | 8.7 | 10.0 | 9.2 |

From 1/3 to 1/2 the exchange fraction gains in every row, by factors of 1.1 to 2.0, and the
energy does not lose. Beyond one half nothing gains consistently: 2/3 lowers the exchange
cost by up to 1.3 in three rows and raises it by up to 1.15 in three, raises the energy cost
by 1.3 to 1.4 in two rows and lowers it by 1.3 in one, and 0.8 raises the energy cost by up
to 1.6 in the trap. The median and the 99th percentile of the stays in G grow with the
target (in the trap of four bosons at M = 16 from 5 and 78 steps at 1/2 to 6 and 118 at 2/3
and 9 and 197 at 0.8). The target stays at one half.

**What remains.** Stays in G are still broad. With the defaults, over 256 runs of 2·10⁵
steps per system, the median stay is 5 to 6 steps (13 for 24 bosons), the 99th percentile 66
to 111 (173 and 210 for the systems of 36 and 24 particles), and the longest about 300 on
the lattices of 16 particles, 900 to 1600 in the other systems up to 36 particles and
4·10³ for 24 bosons. The binning error of the G-sector fraction of a single chain is
therefore still not trusted, and the tests estimate that fraction from independent
replicas. A `Swap` at the tail, the mirror image of `Swap` in imaginary time, was
implemented and measured against `Swap` at twice its weight, which spends the same attempts:
neither the stays nor the costs changed by more than about twice their errors (ADR 0020), so
it is not part of the move set.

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

**Validated by** `test/moves/detailed_balance_worm.jl`: each worm move, `Reshape` and
`Displace` dominating the chain, against the exact energy of a trapped particle and the exact
G-sector probability on the torus of §12.5 and on a ring under a shifted trap (in the
unshifted trap no recede is refused, since its ratio e^{τΣV} is at least one, so only the
shifted cases test the bead ranges of either end); `Swap` dominating against the exact
exchange of two bosons. Mutants that drop (m̄/g)^{d/2} from Close or Σ/Σ′ from `Swap`,
double the walk variance at an end, drop the potential of the new beads, charge the old
tail's potential to a tail advance (74σ and 5σ) or a tail recede one place too far (11σ),
reverse the tail walk, or let `Reshape` cross the gap each fail. `test/moves/pruning.jl` and
`test/moves/worm.jl` check pruning and the sector bookkeeping.

### 12.5 Weight of the G sector

The fraction of the chain spent in G is fixed by the extended target alone, so it tests the
normalisation of every worm move and not only the Z-sector marginal. The gaps of the worm
are 1 ≤ g ≤ m̄, the largest gap of `OpenClose`, whichever moves are present.

For ideal particles the sums over configurations factorise over permutation cycles. A
closed cycle of k particles is a ring of kM links with partition function z_k, and the
Z sector sums to N! Z_N with the recursion Z_n = (1/n) Σ_{k=1}^{n} z_k Z_{n-k} of §11. In G
the cycle that holds the head lacks g links and g - 1 beads; it is an open chain of kM - g
links and kM - g + 1 beads with weight

    W_k(g) = ∫ Π_{present links} ρ₀(τ) Π_{present beads} e^{-τV}

integrated over all its beads, head and tail included. There are N M choices of the head
bead, (N - 1)!/(N - k)! ways to complete the head's cycle to length k, and the remaining
N - k particles sum to (N - k)! Z_{N-k}. Hence

    P(G)/P(Z) = C · N M · (N - 1)! Σ_g Σ_k W_k(g) Z_{N-k} / (N! Z_N)
              = w (4πλm̄τ)^{-d/2} / (N m̄) · Σ_{g=1}^{m̄} Σ_{k=1}^{N} W_k(g) Z_{N-k} / Z_N

with C of the extended target. Particles kept distinguishable (no `Swap` and no `Permute`)
have only k = 1, and Z_{N-1}/Z_N becomes 1/z_1: the ratio is then the one-particle ratio
whatever N, because the N head particles share the factor 1/N of C.

On the torus without a potential every link is the image-summed ρ_T of §1, which integrates
to one over the box, so W_k(g) = L^d for every k and g while
z_k = (Σ_m e^{-kβλ(2πm/L)²})^d, and

    P(G)/P(Z) = w (4πλm̄τ)^{-d/2} L^d / N · Σ_k Z_{N-k} / Z_N

With a potential that is a sum over the coordinates, z_k and W_k(g) are products over the
dimensions of the traces and of the end-summed powers of the one-coordinate transfer matrix
T = ρ_T(τ) e^{-τV}: z_k = (Tr T^{kM})^d and W_k(g) = (∫ e^{-τV(x)} (T^{kM-g} 1)(x) dx)^d. For
the harmonic trap in a box the potential acts on the wrapped coordinate, V = x²/2 on
[-L/2, L/2), and the matrix is built on a grid. In an unbounded trap the chains are Gaussian
and W_k(g) is a tridiagonal determinant per dimension.

A change of the definition of C changes the prefactor in these expressions and nothing
else.

**Which systems allow a precise test.** The spread of independent replicas is an error bar
of the G fraction only if the time spent in G has a finite variance. A G configuration Y
leaves G through Close, which regrows the gap as a bridge b and accepts with min(1, 1/R),
where

    R(Y, b) = C N M m̄ e^{τΣV_int} / ρ₀(h, t; gτ)

is the ratio of the Open that restores Y from the closed configuration X = Y ∪ b (pair terms
omitted for ideal particles). If only Close moved Y, the chain would stay in Y for a geometric
time of mean 1/E_b[min(1, 1/R)]. Seen from a random time in G, the mean sojourn is the second
moment of the sojourns per entry divided by the first, so the variance is finite when
E_G[1/E_b[min(1, 1/R)]] is. Since π_Z R = π_G × (bridge density) up to a constant, and by
Jensen's inequality 1/E_b[1/R] ≤ E_b[R], a sufficient condition is

    E_Z[R²] ∝ E_{G × bridge}[R] < ∞ .

Moves that change Y inside G are left out of this argument; the condition is meant as a
sufficient criterion, and it is not a necessary one.

In the unbounded trap log R is, up to a constant, the quadratic form x·Bx/2 in the beads of
X, with B = τ on the g - 1 beads of the gap plus (2λgτ)^{-1} on the head-tail difference,
against the Z action x·Ax/2. The moment E_Z[R²] is finite only if A - 2B is positive
definite. The kinetic term breaks that for short gaps, because the head-tail difference of
a free Z ring has variance 2λτ g(M - g)/M, which needs g > M/2; the potential term breaks it for
long gaps when the removed beads sit far out in the trap (one bead alone needs τ² < 2 in
units of the trap). For one particle at β = 1, M = 10 every gap except g = 5 fails, and for
every 4 ≤ M ≤ 10 and 0.5 ≤ τ ≤ 2 some gap fails. In that regime replica means of the G
fraction are skewed: at 200 replicas they scattered by -8 to +5 of their nominal errors
around the exact value.

On a torus R is bounded. The image sum ρ_T(h, t; gτ) is smallest at a separation of L/2 along
every axis and the potential is bounded by V_max on the cell, so

    1/A_close ≤ R_max = max_g w (g/m̄)^{d/2} ρ̃_g(L/2)^{-d} e^{τ(g-1)V_max},
    ρ̃_g(u) = Σ_n e^{-(u + nL)²/(4λgτ)} .

Every Close attempt then succeeds with probability at least 1/R_max, the stay in G is
bounded by a geometric law, and every moment is finite. The bound is a useful criterion only
when R_max is moderate: it grows as e^{dL²/(16λτ)} in the free case, so the box must be of the
size of the cloud and the time step not too fine. The precise tests use the unit trap on a
torus of side 3 at β = 3, M = 6 (R_max = 52 at w = 1, with V_max = dL²/8 in the corners of
the cell) and free bosons on a torus of side 2.5 at β = 1, M = 4 (R_max = 22 at w = 0.5). A
free torus of side 4 at M = 16 has R_max ~ 5·10²⁵, where the bound guarantees nothing.

**Validated by** `test/moves/worm_normalisation.jl` (the G-sector fraction of one to three
particles, bosons and distinguishable, in the trap on the torus and free, at sector weights
0.05 to 1), `test/helpers/stationarity.jl`, and `test/moves/worm_references.jl`, which checks
the references of `test/helpers/worm_references.jl`. `examples/thesis_worm_energies.jl`
runs the thesis benchmark of §12.4.

### 12.6 Head-to-tail distribution

The distribution of the worm's ends tests the G-sector conditional itself, beyond its total
weight. For ideal particles the G configurations of §12.5 with gap g and a head cycle of k
particles have the weight W_k(g) Z_{N-k}, whatever C, so the gap distribution is

    P(g | G) = Σ_k W_k(g) Z_{N-k} / Σ_{g′,k} W_k(g′) Z_{N-k} ,

with g′ over 1..m̄. It does not depend on w, and on m̄ only through the range of the gaps. Given g and k, the head and the tail
are the ends of an open chain of ℓ = kM - g links, so along each axis their displacement is
distributed as the finite-M density matrix of that chain, ∝ ∫ e^{-τV(h)} T^ℓ(h, t) with the
transfer matrix T of §12.5. The observable is the Fourier moment

    c_q(g) = ⟨cos(2πq(h_a - t_a)/L)⟩_g = Σ_k W_k(g) Z_{N-k} c_q^{(ℓ)} / Σ_k W_k(g) Z_{N-k}

with c_q^{(ℓ)} the moment of one open chain. It is bounded, and its period L makes it the same
for every image of the displacement. Free particles on a torus have c_q^{(ℓ)} = e^{-λℓτ(2πq/L)²};
in the unbounded trap the chain is Gaussian with the end-to-end variance uᵀA⁻¹u, u = e₁ - e_n,
of its tridiagonal precision matrix, and c_q^{(ℓ)} = e^{-(2πq/L)² uᵀA⁻¹u/2}. On the torus of the
tests at q = 1 the moments lie between 0.03 and 0.34 and fall with the number of bosons,
because longer head cycles carry longer chains.

`test/helpers/worm_references.jl` gives P(g | G) and c_q(g) (`head_tail_reference`), and
`test/moves/worm_references.jl` checks them against the Gaussian chains on a wide ring and
against the free closed forms.

**Validated by** `test/moves/worm_head_tail.jl`: P(g | G) and c_q(g) of one to three bosons
in the trap and free on the torus of §12.5, against the exact values over 24 replicas.

### 12.7 G-sector estimators

The ratio of the G and Z sectors is the Green's function, once the constant C is divided
out. We first derive the relation and then the estimators.

**The ratio of the sectors.** Write G(x, y; t) = ⟨ψ†(y, t) ψ(x, 0)⟩ for 0 < t < β, with
ψ†(y, t) = e^{tH} ψ†(y) e^{-tH}: a particle is removed at x at time 0 and restored at y at
time t, and the other N - 1 particles propagate in between. In first quantisation
Z_N G(x, y; t) = Tr[e^{-(β-t)H_N} ψ†(y) e^{-tH_{N-1}} ψ(x)] is a path integral over N - 1
closed worldlines and one open worldline that ends at x at time 0 and starts at y at time t.
The G configurations of §12 with head h at x, tail t at y and gap g are exactly its
discretisation at t = gτ: the head is the last bead before the gap, the tail the first after
it, and the g links and g - 1 beads in between are absent. Summing the extended weight of §12
over the G configurations with gap g and fixed ends, the N choices of the head particle cancel
the 1/N! of the bosonic sum, and the M choices of the head slice are equal by translation in
imaginary time. Hence

    P(G, g, h ∈ dx, t ∈ dy) / P(Z) = C M G_M(x, y; gτ) dx dy ,

which defines the finite-M Green's function G_M. For ideal particles it is
G_M(x, y; gτ) = Σ_k ρ_ℓ(x, y) Z_{N-k}/Z_N with ρ_ℓ the open chain of ℓ = kM - g links of
§12.5 between the fixed ends, so ∫∫ G_M = Σ_k W_k(g) Z_{N-k}/Z_N. Summing over g reproduces
P(G)/P(Z) of §12.5, and at t = 0 the same sum with ∫ dx over the diagonal would give
Σ_k z_k Z_{N-k}/Z_N = N, the normalisation of the one-body density matrix. The relation
holds for every sector weight w and every largest gap m̄; only the range of the gaps
depends on m̄.

Two conventions of G_M follow from the extended weight. First, the head and the tail carry
the full bead weight e^{-τV}, so the open chain is e^{-τV(x)} ⟨x| (e^{-τK} e^{-τV})^ℓ |y⟩,
which is e^{-τ[V(x) + V(y)]/2} times the symmetric Trotter form ⟨x| (e^{-τV/2} e^{-τK} e^{-τV/2})^ℓ |y⟩
of the textbook estimator. The two are the same for a uniform system and differ at order τ
under a potential. Under `TakahashiImada` V is the effective potential W of §17 and the ends
are read unshifted, so the estimators are not of fourth order there. Second, t ≥ τ: the
smallest gap is one link, and the equal-time density matrix is the limit t → 0. Read at
t = τ, n(r) and the condensate fraction differ from their equal-time values at order τ,
whatever the order of the action. For free bosons the k = 1 term of n(0) is
ρ_T(0; β - τ)/ρ_T(0; β), which is (β/(β - τ))^{d/2} ≈ 1 + d/(2M) in a box much wider than the
thermal wavelength; on the torus of the tests (d = 2, L = 2.5, β = 1) the images reduce the
excess to 0.20 at M = 4 and 0.008 at M = 64. The references of the tests are exact at finite
M and at the hole time τ, so the tests are exact, and both biases are relative to the
continuum equal-time quantities.

**Estimator.** A sample is taken at every scheduled step in either sector. A closed
configuration contributes b = 1, an open one a = f(h, t, g)/(C M) and b = 0, where f is the
quantity estimated. The ratio of the means is

    ⟨a⟩ / ⟨b⟩ = Σ_g ∫∫ f(x, y, g) G_M(x, y; gτ) dx dy ,

an unbiased ratio of two averages over one chain, whose error the `RatioAccumulator` gives
by the delta method with blocking (§16). C is that of the sector weight of the current
`measure!` call, which is frozen there. Calls with different weights pool correctly, because
each sample estimates P(Z) G_M in its numerator and P(Z) in its denominator. The largest gap,
however, fixes which gaps exist, so `measure!` refuses a worm opened with another m̄ and an
estimator built with another `OpenClose` than the one it runs with.

- **`GreensFunction`**: f = [g = g′] cos(k·(h - t))/L^d for each g′ = 1..m̄ and each momentum
  k = 2πn/L of the torus with an integer vector n, |n| ≤ n_max. This is
  G(k, g′τ) = L^{-d} ∫∫ e^{-ik·(x - y)} G_M(x, y; g′τ) dx dy = ⟨a_k†(g′τ) a_k(0)⟩ for the
  plane wave a_k = L^{-d/2} ∫ e^{-ik·x} ψ(x) dx of the box. The imaginary part,
  L^{-d} ∫∫ sin(k·(x - y)) G_M, vanishes: for a real Hamiltonian the cyclic trace gives
  G_M(x, y; t) = G_M(y, x; t), so the integrand is odd under x ↔ y. The cosine has the period L
  along every axis, so the displacement needs no choice of image. The estimator averages f
  over the shell of the vectors n of equal |n|, which contains -n with n, and reports one value
  per shell; k = 0 is the uniform mode a₀ = L^{-d/2} ∫ ψ. At k ≠ 0 f is averaged over regrown
  ends as below. The data that the k = 0 sums and the n(r) histogram hold do not
  give G at k ≠ 0: the former keep no displacement, and the latter only the radial distance
  at g = 1, binned. G(k, t) is therefore one accumulator over the shells, of which the uniform
  mode is the first row. With `MomentumGrid()` every vector n of the cube |n_a| ≤ n_max is a
  row of its own, with the same sample loop: on a lattice the vectors of one shell, such as
  (1, 0) and (0, 1) of a rectangular cell or (5, 0) and (4, 3) of a square one, are
  inequivalent, and their mean is not the momentum distribution in any direction.

  For ideal bosons on a head cycle of k′ particles the displacement is that of an open chain
  of ℓ = k′M - g links, so G(k, gτ) = Σ_{k′} W_{k′}(g) Z_{N-k′} ⟨cos(k·(h - t))⟩_ℓ / (Z_N L^d). For a
  potential that is a sum over the coordinates and even in each, the moment is the product
  Π_a c_{|n_a|}^{(ℓ)} of the one-coordinate moments of §12.6, whose sine parts vanish, and on
  the free torus c_q^{(ℓ)} = e^{-λℓτ(2πq/L)²} gives

      G(k, gτ) = Σ_{k′} e^{-λk²(k′β - gτ)} Z_{N-k′}/Z_N = e^{λk²gτ} n_k ,

  with n_k the canonical occupation of the mode k. At k = 0 it is n₀ = Σ_{k′} Z_{N-k′}/Z_N at
  every g, as below. G(k, t → 0) is the momentum
  distribution n_k; read at t = τ it carries the factor e^{λk²τ} of the free propagation over
  one time step, a bias of order τ like that of the condensate fraction below.
- **`CondensateFraction`**: f = [g = 1]/L^d with b = N instead of 1 for a closed
  configuration, which is G(τ)/N. On a torus the occupation
  of the zero-momentum mode per particle is the condensate fraction of the finite box. It is
  also (1/N) ∫ n(r) dr over the box with n of the next item, and in the thermodynamic limit,
  where n(r) tends to a constant at long range, that constant. For ideal bosons it is exact at
  every τ; with interactions G(τ) differs from G(0) = n₀ at order τ (e.g., by e^{τμ} for a
  condensate with chemical potential μ). A confining potential has no zero-momentum mode, so
  the estimator is refused there.
- **`OneBodyDensityMatrix`**: f = [g = 1] [|h - t| ∈ bin] / v_bin with b = N, averaged over
  regrown ends as below, with the minimum-image
  distance and v_bin the volume of the spherical shell of the bin, which gives the shell
  average of n(r) = (1/N) ∫ G_M(x + r, x; τ) dx. Every shell lies in the minimum-image cell
  when r_max ≤ L/2, which the constructor requires. In units of the density n(0) → 1 as
  τ → 0. For free bosons on the ring n(r) = (L/N) Σ_k ρ_T(r; (kM - 1)τ) Z_{N-k}/Z_N, whose
  shell integrals are sums of error functions over the images.
- **`RegionDensityMatrix`**: the density matrix projected on K disjoint regions A_k (the cells
  of a grid, or shells such as the sites and rings of a lattice), in the orthonormal basis of
  their normalised indicator functions φ_k = 1_{A_k}/√|A_k|. For k ≤ l,
  f = [g = 1] [φ_k(h) φ_l(t) + φ_l(h) φ_k(t)]/2 with b = N, which gives

      ρ_kl/⟨N⟩ = ∫∫ φ_k(x) G_M(x, y; τ) φ_l(y) dx dy / ⟨N⟩.

  The symmetrisation is exact and lowers the variance of the off-diagonal elements: G_M is
  symmetric in x and y, because the extended weight is invariant under the reversal of
  imaginary time, which swaps head and tail (the links ρ_T and the pair action of a link are
  symmetric in its ends, and both ends carry e^{-τV}); for ideal particles
  e^{-τV} (e^{-τK} e^{-τV})^ℓ is a symmetric operator. A worm whose ends lie in regions k ≠ l
  therefore adds half its weight to element (k, l) of the packed upper triangle, and one with
  both ends in region k its full weight to (k, k); an end outside every region adds nothing.
  At gap one, `RegionDensityMatrix` averages this same symmetrised product over the
  independently regrown head and tail candidates with weights aᵢbⱼ. Since the indicator
  factors depend on one end each, the conditional average is exactly the regrowth estimator
  derived below; the shared denominator and symmetrisation are unchanged.
  The matrix is positive semidefinite in expectation, its elements are ratios with the
  shared denominator of `OneBodyDensityMatrix`, and the off-diagonal element of two regions
  measures their phase coherence, |ρ_kl| ≤ √(ρ_kk ρ_ll) by Cauchy-Schwarz.

  For the restricted oscillator functions, which are not orthonormal in the finite box, let
  S_kl = ∫ φ_k(x) φ_l(x) dx and A_kl = ∫∫ φ_k(x) G_M(x, y; τ) φ_l(y) dx dy/⟨N⟩. The
  occupations are the generalized eigenvalues of A v = λ S v, equivalently the eigenvalues
  of S^{-1/2} A S^{-1/2}; this makes them independent of the chosen coordinates in the same
  function span (ADR 0077).

  Its largest eigenvalue λ₀ is that of the one-step matrix G_M/⟨N⟩ within the span of the
  regions. By the Rayleigh-Ritz principle it is at most the largest eigenvalue of the full
  G_M/⟨N⟩ and converges to it from below as the cells shrink; as τ → 0 it becomes the
  Penrose-Onsager condensate fraction within the span. At finite τ it is not a bound of that
  fraction: the end weights and the propagation over one step bias G_M at order τ. On a torus
  without a potential G_M depends on x - y only, so the matrix of a grid of cells commutes with
  the translations of the grid, the uniform vector is an eigenvector with eigenvalue G(τ)/N,
  the condensate fraction of `CondensateFraction`, and no other exceeds it, since the
  zero-momentum mode is the most occupied; for ideal bosons it is ⟨n₀⟩/⟨N⟩ at every τ. In a
  trap the bias is positive, and λ₀ of one particle exceeds one at a coarse step (ADR 0044).
  The trace of the matrix over a complete grid tends to (1/N) ∫ G_M(x, x; τ) dx as the cells
  shrink, which also exceeds one at order τ, by the same mechanism as n(0) above. Dividing λ₀
  by it bounds the quotient by one and cuts the bias in that trap, but on the free torus,
  where λ₀ has no bias, the trace still exceeds one and the quotient falls below the exact
  occupation (ADR 0044). `natural_orbital` therefore reports λ₀ per particle; the tests compare
  it with the exact finite-M matrix and its eigenvalue.

  `occupations` applies the same jackknife separately to every eigenvalue in descending
  order. `coherence(ρ, k, l)` applies it to ρ_kl/√(ρ_kk ρ_ll); this reader is undefined when
  either diagonal occupation is zero, and its error requires the coherence to be a smooth
  function of the matrix.

  λ₀ is a nonlinear function of the elements, so its error is not that of one ratio. The
  largest eigenvalue of a noisy symmetric matrix exceeds that of its mean by
  Σ_{j≠0} ⟨|δρ_{0j}|²⟩/(λ₀ - λ_j) to second order, a bias of order 1/n. `natural_orbital`
  takes the delete-one-block jackknife over the k complete blocks of §16: with θ the largest
  eigenvalue of the ratios of all k blocks and θ₍ₗ₎ that with block l left out,

      λ₀ ≈ k θ - (k - 1) θ̄,    error² = (k - 1)/k Σ_l (θ₍ₗ₎ - θ̄)²,

  θ̄ the mean of the θ₍ₗ₎. The correction removes the bias of order 1/n, and for a linear
  function the error equals the batch-means error of §16 to first order. The k
  eigendecompositions cost O(k K³) once per reading, nothing per sample.

**End regrowth.** At a G sample with gap g let h be the head, h⁻ the bead before it, t the
tail and t⁺ the bead after it. The head has one present link, h⁻ → h on slice j_h - 1, and the
tail one, t → t⁺ on slice j_h + g (mod M); the g absent links between them couple the two ends
to nothing. The pair action couples links of one slice only, and the two present links share a
slice only at g = M - 1. Hence, unless g = M - 1 and either a pair interaction is present or
the open chain is the one link t → h (a head cycle of one particle, h⁻ = t), the extended weight
of §12 given every other bead is a product, and h and t are independent with the densities

    π_h(x) ∝ ρ_T(h⁻, x; τ) w_h(x),    w_h(x) = e^{-τV(x)} Π_q e^{u(h⁻ → x, link of q)} ,
    π_t(x) ∝ ρ_T(x, t⁺; τ) w_t(x),    w_t(x) = e^{-τV(x)} Π_q e^{u(x → t⁺, link of q)} ,

with the pair action u against the present link of every other particle q on the same slice,
and V the effective potential W under `TakahashiImada`. At g = 1 a `System` has M ≥ 3, so the
condition always holds there.

The estimator replaces f(h, t) by its average over K + 1 candidates of each end. Candidate 0 is
the stored end, x₀ = h; candidates 1..K are drawn from ρ_T(h⁻, ·; τ), a free Gaussian step of
variance 2λτ per axis wrapped into the box. The joint density of the candidates is
π_h(x₀) Π_{i≥1} ρ_T(h⁻, x_i). Given the unordered set {x₀, .., x_K}, the probability that the
stored end is x_i is therefore

    π_h(x_i) Π_{j≠i} ρ_T(h⁻, x_j) / Σ_l π_h(x_l) Π_{j≠l} ρ_T(h⁻, x_j) = w_h(x_i) / Σ_l w_h(x_l) = a_i ,

because the common factor Π_j ρ_T(h⁻, x_j) cancels. Hence E[f(h, t) | set] = Σ_i a_i f(x_i, t), and
the same holds for the tail with weights b_j. The two ends are independent given the rest, so

    f̃ = Σ_{i,j} a_i b_j f(x_i, y_j)

has the expectation of f(h, t) in the G sector for every K, and replaces f in the estimator
without a change of normalisation. The weights lie in [0, 1], so f̃ is bounded by the
largest value of f, whatever the potential or a hard core; an importance weight
w(x_i)/w(h) relative to the stored end alone would be unbounded where w(h) is small. K = 0 is
the stored ends. Where the condition fails the estimator keeps the stored ends: whether it
holds depends on g, the slices, the permutation and the interaction, all of which the
expectation conditions on, so the mixture stays unbiased. Each regrowth costs 2K Gaussian
steps in d dimensions and 2(K + 1) evaluations of V and of N - 1 pair actions.

**Which estimators gain.** f̃ is the conditional expectation of f over the ends, so it lowers
the variance by the part that the ends alone carry, and not at all where f does not depend
on them.

- **n(r)** at g = 1: f̃ bins all (K + 1)² head-tail distances with the weights a_i b_j.
- **G(k, gτ)** at k ≠ 0 and every gap: f = cos(k·(h - t)), and

      f̃ = Σ_{i,j} a_i b_j cos(k·(x_i - y_j)) = Re[(Σ_i a_i e^{ik·x_i}) (Σ_j b_j e^{ik·y_j})^*] ,

  so the cost is linear in K per momentum vector: one complex exponential per axis and
  candidate, n_max products for the other harmonics, and one product over the axes per
  candidate and vector. One set of candidates serves every row of the sample, a shell or a
  vector of the grid.
- **G(0, gτ) and `CondensateFraction`**: f = [g = g′]/L^d depends on the configuration only
  through the sector and the gap, so f̃ = f (Σ_i a_i)(Σ_j b_j) = f: the regrowth is the
  identity. The free propagator ρ₀(h, t; gτ) over the gap does not enter f, because the gap
  links are absent from the extended weight; it enters only the acceptance of Close. A
  regrown end therefore changes no factor of the uniform-mode estimator, and with n_max = 0
  `GreensFunction` reads neither the ends nor the plane waves, nor does `CondensateFraction`.
  With n_max > 0 the uniform mode is computed with the other shells from the candidates, and
  (Σ_i a_i)(Σ_j b_j) is one up to rounding: it equals the n_max = 0 value to 10⁻¹² relative,
  and to the bit at K = 0. Measured, the variance ratio of G(0, gτ) with and without
  regrowth is one within the scatter of the replicas.

**Gain.** ADR 0047 (n(r)) and ADR 0049 (G(k, gτ)) record the measurements behind K = 4,
the default of both. On short chains the efficiency at fixed error grows about eightfold for
n(r) and tenfold for G(k ≠ 0, gτ), at 1.1 to 1.3 times the run time. The gain falls with M: a
candidate lies within √(2λτ) per axis of the neighbouring bead, which spans fewer bins as τ
shrinks, and the share of G samples with gap 1 falls with the number of gaps. For G it grows
with |k|, because the phase of a high harmonic is decorrelated by one link, and falls with the
length of the open chain, whose end links carry a smaller part of the displacement; on a long
chain the regrowth breaks even at the lowest shell and wins above it. With a pair interaction
the gap M - 1 is not regrown and pays the run time alone.

The draws take the generator of the system, so measuring with K > 0 changes the random
numbers the moves see after it, not the distribution they sample. A bias check over 1002
replicas at K = 4 finds every value of G within 1.6 errors of the exact finite-M one (ADR
0049).

The replica spread is an error bar of these ratios on the systems of §12.5 on which Close is
bounded, for the same reason as for the G fraction.

**Validated by** `test/observables/greens_function.jl`, `one_body_density_matrix.jl`, `end_regrowth_harmonic.jl`, `end_regrowth_contact.jl` and `worm_estimators_contract.jl`: G(k, gτ), the condensate fraction
and n(r), with the end regrowth at K = 4, of one to three bosons in the trap on the torus of
§12.5, free on rings and tori, in a periodic well (which separates the gaps and the two axes
of the grid), with pair interactions and under `TakahashiImada`, against
`test/helpers/worm_references.jl` over 24 replicas. Dropping the pair weights shifts n(r) by
up to 26 errors and G(k, τ) by 44; uniform candidate weights fail G(k, gτ) by up to 42.
`test/observables/region_density_matrix_cells.jl` and `region_density_matrix_shells.jl` compare `RegionDensityMatrix` and its largest
eigenvalue with the exact finite-M matrix of ideal bosons (`region_matrix_reference`) on cells
and shells, canonical and grand canonical; on the free ring and torus the eigenvalue equals
`CondensateFraction` chain by chain.

### 12.8 Grand-canonical ensemble: Insert, Remove and the compressibility

**Target.** With `GrandCanonical(μ; capacity)` the particle number N varies in 0..capacity.
The labelled Z-sector weight of §1 becomes

    π(X, N) ∝ e^{βμN} / N! · Π_{links} ρ_T · Π_{beads} e^{-τV} · Π_{pairs} e^{u}

and a G configuration with n stored worldlines, the open one included, carries
e^{βμn}/n! · C(n) · (the product over its present beads and links), with C(n) of §12 at
N = n. The G sector holds n slots whatever the gap, so the factor e^{βμn} does not change
along a worm: `Swap`, `Displace`, `Reshape` and the steps of `AdvanceRecede` by k < M links
keep n and their acceptances are those of §4, §5, §12.2 and §12.3; its steps by a whole
worldline change n by one (§12.10). The thesis instead weighs each present link with e^{τμ},
which puts e^{±kτμ} into Advance/Recede; both are valid G weights, as §12 shows for any choice
that leaves the Z sector alone, and ours keeps every canonical move unchanged. A G-sector
estimator that needs the thesis's weight multiplies by e^{-τμg}. Open/Close keep n, so μ
cancels from them.

**Labels.** The weight of a configuration does not depend on which labels its worldlines
carry, and every move picks particles uniformly or by their positions, so the chain on
labelled configurations lumps onto configurations of unlabelled worldlines. A class of n
distinct worldlines has n! labelled members, and its weight is e^{βμn} times the product,
without the 1/n!. Insert puts the new worldline in slot N + 1, and Remove deletes slot p and
moves slot N into it (`remove_worldline!`): from any member of a class each reaches exactly
one member of the target class, so in the lumped chain each is the other's unique inverse,
and detailed balance is checked with the unlabelled weights.

**Insert** (Z, N → G, N + 1), with probability 1/2 when `OpenClose` acts in Z (Open takes the
other half). Pick the tail slice j_t uniformly among M, the gap g uniformly in 1..m̄ and the
tail position x from a density q on the box, then draw the M - g links of the new worldline as
a free walk from x (`free_walk!`), which ends at the head on slice j_t + M - g. The g - 1 beads
between head and tail are absent. The proposal density is

    T_insert = (1/2) (1/M) (1/m̄) q(x) Π_{new links} ρ_T(τ),

since the wrapped walk has the image-summed link density of §1.

**Tail density.** Any q that is positive on the whole box, exact to sample and exact to
evaluate gives a valid pair of moves, because q enters T_insert and nothing else; it changes
only how often an insert lands where it is accepted. q depends on x alone, not on the
configuration, so Remove evaluates it at the tail of the worldline it deletes without
reconstructing anything. The potential type chooses it at compile time (`tail_density`):

- q(x) = L^{-d}, uniform, for every potential that does not say where the particles are.
  Drawn as x_a = wrap(L(u_a - 1/2)) with u_a uniform in [0, 1).
- In a `HarmonicTrap`, the Gaussian of standard deviation σ about the origin wrapped into the
  box,

      q(x) = Π_a (2πσ²)^{-1/2} Σ_n e^{-(x_a + nL)²/(2σ²)},

  with σ = min(s_1, L) and s_1 the one-particle cloud size of the trap (`cloud_size`). A
  normal draw y_a of standard deviation σ wrapped into the box, x_a = wrap(y_a), has exactly
  this density: every y_a = x_a - nL lands on x_a, so the density of x_a is the sum over the
  images n. Nothing is truncated or redrawn, so no correction enters. The image sum is that of
  the torus propagator (§1, `image_weight`) with c = 1/(2σ²); σ ≤ L keeps the images it leaves
  out below the double-precision resolution of the sum. A trap with k ≤ 0 has an infinite
  cloud, so σ = L, and q is uniform to a relative 2e^{-2π²}, about 10⁻⁸, per coordinate.

The thermal cloud is the marginal of one bead of a single particle in the trap in the
continuum limit, which is what a worldline of its own, the inserted one, follows in an ideal
gas. Then e^{-τΣV_new}/q(x) is close to constant over the draws and the insert acceptance does
not fall with the volume L^d of the box, as it does for the uniform q.

**Remove** (G, N + 1 → Z, N), with probability 1/2 when `OpenClose` acts in G (Close takes
the other half), if the open worldline is a particle of its own, `next[p_h] = p_h`; otherwise
the attempt is the identity. It deletes that worldline: T_remove = 1/2. Removing the inserted
worldline gives back X, and inserting a worldline of its own of gap g at the tail of Y gives
back Y, so the pair is unique in both directions.

**Acceptance.** The new worldline brings M - g links and M - g + 1 beads, and the walk density
cancels its kinetic weight:

    A_insert = min(1, e^{βμ} C(N + 1) M m̄ / q(x) · e^{-τΣV_new + Σu_new})
             = min(1, w e^{βμ} (4πλm̄τ)^{-d/2} / ((N + 1) q(x)) · e^{-τΣV_new + Σu_new})

and A_remove is the inverse ratio at N + 1 stored worldlines, with the removed beads and
links, q at the removed tail and the m̄ the worm recorded. For the uniform q the factor
1/q(x) is L^d. The 1/(N + 1) is that of C; with labelled weights it
would arise from the 1/N! together with a uniform choice of the new label, which the
lumping makes unnecessary. An insert into a full system (N = capacity) is the identity: the
target is restricted to N ≤ capacity, and no transition crosses the restriction.

N = 0 is a valid Z configuration. `Displace`, `Reshape` and Open act on it as the identity,
and Insert leaves it.

**Compressibility.** In the grand-canonical ensemble ∂⟨N⟩/∂μ = β⟨δN²⟩, so

    κ_T = (1/n²) ∂n/∂μ |_{β,V} = β V ⟨δN²⟩ / ⟨N⟩²,   n = ⟨N⟩/V, V = L^d.

`Compressibility` accumulates N² and N jointly (`RatioAccumulator`) and estimates
κ_T = βV(⟨N²⟩ - ⟨N⟩²)/⟨N⟩² from the two means. Its error is that of the linearised series
c_a N² + c_b N with c_a = βV/⟨N⟩² and c_b = -2βV⟨N²⟩/⟨N⟩³, the gradient of κ_T in the two
means, under the blocking of §16.

**G-sector estimators.** The ratio of §12.7 holds sector by sector in n: a G configuration
of n stored worldlines has the weight e^{βμn} C(n) times that of the canonical extended
ensemble of n particles, and `measure!` divides each open sample by the C(n) M of its own n.
Summing over n,

    ⟨a⟩ / ⟨b = 1⟩ = Σ_n P(n) Σ_g ∫∫ f G_{M,n} ,   P(n) = e^{βμn} Z_n / Σ_m e^{βμm} Z_m ,

the average over the particle number of the canonical estimate, with G_{M,n} the Green's
function of n particles propagated with H. `GreensFunction` is this average unchanged: the
grand-canonical Green's function ⟨ψ†(y, t) ψ(x, 0)⟩ propagated with K = H - μN is
e^{-μt} times it, because ψ lowers N by one for the time t. A quantity per particle is not
an average of per-particle samples: dividing each open sample by its own n would give
Σ_n P(n) G_n/n, which is not the fraction ⟨n₀⟩/⟨N⟩ of the ensemble. `CondensateFraction` and
`OneBodyDensityMatrix` therefore take b = N for a closed configuration, so the denominator
is ⟨N⟩ and

    n₀/N = Σ_n P(n) G_n(τ) / Σ_n P(n) n ,   n(r) = Σ_n P(n) ∫ G_{M,n}(x + r, x; τ) dx / Σ_n P(n) n .

In the canonical ensemble b = N is a constant and both reduce to §12.7. The pair
distribution, the cycle distribution and the winding superfluid fraction divide by a
function of N as well; §12.9 gives them the same form.

**Exact references.** P(N) ∝ e^{βμN} Z_N on N = 0..capacity, with the canonical finite-M
Z_N and E_N of §11: from the cycle recursion for ideal bosons in the trap and on the ring,
and for two bosons with a harmonic pair interaction from the separation into centre of mass
and relative coordinate (Z_2 = (Z_id + Z_ex)/2). ⟨N⟩, κ_T and ⟨E⟩ = Σ_N P(N) E_N follow.

**Validated by** `test/moves/detailed_balance_grand_canonical.jl`, `OpenClose` dominating:
⟨N⟩, κ_T and the energy of ideal bosons in a trap and in a large box, under `TakahashiImada`
at τ = 2 (where the correction (τ²/24)x² of an inserted worldline is large), with a harmonic
pair, and free on a ring, against the exact values, P(N) by Hotelling's test. Every factor of
A_insert and A_remove, removed or altered one at a time, fails one of these (q without its
image sum: ⟨N⟩ 7.4 against 4.1). No exact grand-canonical reference exists for a pruned
interaction, so `test/moves/grand_canonical.jl` covers it through `check_invariants` while N
runs through 0..capacity. `test/observables/worm_estimators_grand_canonical.jl` compares the
G-sector estimators of free bosons on a ring with the P(n) averages of the canonical
references of §12.7.

### 12.9 Estimators per particle in the grand-canonical ensemble

**Ratio of averages.** `PairDistance`, `PermutationCycles` and `WindingSuperfluidFraction`
estimate a quantity per particle or per pair, a/b with b a function of N: b = M N(N - 1)/2
for the pairs of all slices, b = N for the particles, b = 2dλβN for the superfluid fraction.
In the grand-canonical ensemble the estimate is ⟨a⟩/⟨b⟩, a ratio of two ensemble averages,
not the average ⟨a/b⟩ of the per-sample ratios. The reason is that the physical quantity is
a ratio of two extensive averages of the ensemble. The fraction of the particles in cycles
of length k is the mean number of such particles over the mean number of particles; the
superfluid fraction is the superfluid density over the density; the mean square pair
distance is the second moment of the two-body density ρ₂(r₁, r₂), whose integral is
⟨N(N - 1)⟩. The average of the per-sample ratios instead weighs every configuration alike
whatever its N, Σ_N P(N) a_N/b_N, which is no property of the ensemble, and it is undefined
where b vanishes (N = 0, or N < 2 for the pairs). The two agree when N does not fluctuate:
in the canonical ensemble, and in the thermodynamic limit, where δN/N → 0. In the finite
ensemble restricted to N ≤ capacity, which the sampler samples exactly, only the ratio of
averages is the thermodynamic quantity, as for `CondensateFraction` in §12.8.

**Winding superfluid fraction.** The derivation of §14 carries over with the grand
potential Ω in place of F. With the walls moving at v, a configuration of N particles and
winding W carries the phase e^{i m v·WL/ħ} and the weight e^{βμN} of the ensemble, so

    e^{-β(Ω_v - Ω_0)} = ⟨e^{i m v·WL/ħ}⟩ ,    β ∂²Ω_v/∂v² |_{v=0} = (m²L²/ħ²) ⟨W²⟩/d

with the average over the grand-canonical ensemble. The normal mass is ∂²Ω_v/∂v² at fixed
μ, and the total mass is m⟨N⟩, hence

    ρ_s/ρ = L² ⟨W²⟩ / (2 d λ β ⟨N⟩) .

At fixed N it is the canonical F_v, and the two derivatives agree to O(v²): Ω_v is the
Legendre transform of F_v, ∂Ω_v/∂v = ∂F_v/∂v at the stationary N, and the correction from
the change of that N with v carries ∂²F/∂v∂N, which vanishes at v = 0 since F_v is even in v.
The local profile of §14 is a ratio of sums over the samples already, so in the
grand-canonical ensemble it is ρ_s(r)/ρ(r) with

    ρ_s(r) = (L/(2dλβ)) ⟨W · Σ_l X_l δ(r - r_l)⟩ ,    ρ(r) = ⟨Σ_beads δ(r - r_b)⟩ / M ,

both grand-canonical averages. The sum rule of §14 holds configuration by configuration, so
∫ρ_s(r) dr = L²⟨W²⟩/(2dλβ) = ⟨N⟩ ρ_s/ρ and ∫ρ(r) dr = ⟨N⟩: the profile weighted by the
density averages to the global fraction.

**Cycles and pairs.** The fraction of the particles in cycles of length k is ⟨n_k⟩/⟨N⟩,
with n_k the number of particles in cycles of length k; Σ_k n_k = N, so the fractions add up
to one, and the exchange fraction is 1 - ⟨n_1⟩/⟨N⟩. `distribution` divides the counts
summed over the samples by their sum, which is this ratio in both ensembles; the lengths run
to the capacity. The mean square pair distance is ⟨Σ_j Σ_{p<q} r²_{pq}⟩/⟨M N(N - 1)/2⟩, and
the pair-distance distribution, the histogram summed over the samples divided by its sum,
is ⟨histogram⟩/⟨pairs below rmax⟩: the distribution of the distance in the two-body density
of the ensemble, conditioned on r < rmax as in the canonical ensemble. A configuration with
N particles thus counts with its N, or with its N(N - 1)/2 pairs.

**One mechanism, both ensembles.** Each sample is the pair (a, b). The grand-canonical
estimators accumulate the two series in a `RatioAccumulator` and estimate ⟨a⟩/⟨b⟩ with the
error of the linearised series (a - Rb)/⟨b⟩ (§16). In the canonical ensemble b is a
constant, ⟨a⟩/⟨b⟩ = ⟨a/b⟩ and the linearised series is a/b - R: a `BinningAccumulator` of a/b
gives the same mean and error, and keeps the canonical numbers bit for bit, which a ratio
of two sums would change by rounding. The ensemble type selects the accumulator when the
observable is built (`per_particle_accumulator`), and an observable built for one ensemble
refuses a system of the other. An empty configuration adds a = b = 0 to both series; when
⟨b⟩ = 0, `estimate` throws.

**Exact references.** P(N) ∝ e^{βμN} Z_N on N = 0..capacity as in §12.8, with the canonical
finite-M values of each N. For ideal bosons on a ring, n_k of N particles averages to
z_k Z_{N-k}/Z_N, and ⟨W²⟩_N is the twisted-boundary sum of §13, so
⟨n_k⟩ = Σ_N P(N) z_k Z_{N-k}/Z_N and ⟨W²⟩ = Σ_N P(N) ⟨W²⟩_N. For bosons in the harmonic
trap with the pair potential κr²/2, Σ_{p<q}|x_p - x_q|² = N Σ_p |x_p|² - N²|X|², so N bosons
are N ideal bosons at ω′ = √(1 + Nκ) whose centre-of-mass ring, closed under every
permutation, has ω = 1: Z_N is the ideal-boson recursion at ω′ times z_cm(1)/z_cm(ω′)
(`pair_ladder`, the primitive counterpart of `ti_pair_ladder`). The
canonical ⟨r²⟩ per pair and exchange fraction of N = 2 and 3 then give
⟨r²⟩ = (P(2) r²₂ + 3P(3) r²₃)/(P(2) + 3P(3)) and the exchange fraction
(2P(2)p₂ + 3P(3)f₃)/⟨N⟩. The pair-distance distribution takes the same weights. In one
dimension x_p - x_q at one slice is a Gaussian mixture over the permutation classes. For
N = 2 the relative coordinate (mass 1/2) is periodic or antiperiodic. For N = 3 the Jacobi
modes q₁ = (x₁ - x₂)/√2 and q₂ (mass 1) are periodic for the identity, and a cycle of three
turns the (q₁, q₂) plane by ±2π/3, which keeps the covariance isotropic, so
Var(x_p - x_q) = 2v(2π/3) with v(φ) the variance of a ring twisted by φ. A transposition
makes the mode along its own pair antiperiodic and the one across it periodic; a given pair
is that pair with probability 1/3 and lies at 60° to it otherwise, with variances 2v(π) and
(v(π) + 3v(0))/2 (`trapped_pair_mixture`). The distribution of the distance below a is then
Σ_N P(N) N(N - 1)/2 F_N(a) normalised, F_N the probability of |x_p - x_q| < a in the
mixture of N. For ideal bosons on a ring in a periodic potential the local winding fraction is the ratio of the superfluid weight and the bead density summed over the
samples, so with the canonical Z_N ρ_s,N(x) and Z_N ρ_N(x) of §14, which carry the common
factor Z_N, it is Σ_N e^{βμN} Z_N ρ_s,N(x) / Σ_N e^{βμN} Z_N ρ_N(x) integrated over each bin,
and the global fraction Σ_N e^{βμN} Z_N ∫ρ_s,N / Σ_N e^{βμN} N Z_N
(`grand_canonical_winding_profile`).

**Validated by** `test/observables/per_particle_grand_canonical.jl` (exchange, winding and
cycle fractions on a ring and ⟨r²⟩ in a trap against the exact ratio of averages, which the
average of per-sample ratios misses by 6 to 34 errors), `test/distributions/pair_distance.jl`
(the pair-distance distribution, which refuses the per-sample weights at p ~ 10⁻¹³) and
`test/scenarios/lattice_ring_superfluid.jl` (the local winding fraction of up to three bosons
on a ring with two wells, which refuses the per-sample average at 11 errors).

### 12.10 Grand-canonical ensemble: a whole worldline at either end of the worm

**Why.** Insert and Remove (§12.8) change N only through a worm that is a worldline of its own,
`next[p_h] = p_h`. Every accepted insert is matched by an accepted remove, so the rate of
changes of N is at most the fraction P(own | G) of G configurations of that kind, a property
of the target. In a degenerate cloud the worm mostly sits in a long exchange cycle and that
fraction is small (0.085 at ⟨N⟩ = 20, 0.034 at ⟨N⟩ = 43 in the contact clouds of ADR 0046).
The steps below add or remove a worldline wherever the worm is. In those clouds they raise the efficiency at fixed
error of ⟨N⟩ by about 2.6 at ⟨N⟩ = 43 and 1.8 at ⟨N⟩ = 20 with the move set of 0046, and lose
nothing at ⟨N⟩ = 2.3 (docs/architecture/decisions/0055-advance-recede-by-a-whole-worldline.md).

**The step.** In the grand-canonical ensemble `AdvanceRecede` picks, after the end (head or
tail) and the direction (advance or recede) with probability 1/2 each, the step k uniformly
among 1..K and M, each with probability 1/(K + 1), K = min(slices, m̄ - 1). For k ≤ K it is
the step of §12.2. For k = M:

- **Advance** at the head: a free walk of M steps (`free_walk!`) from the head, forwards in
  imaginary time; its M beads lie on the M slices after the head, one each, and the last is the
  new head, on the head's slice. At the tail: the same walk from the tail backwards; the last
  bead is the new tail, on the tail's slice. The gap g and its slices are unchanged, the open
  worldline gains M links and M beads, and the number of stored worldlines grows from n to
  n + 1. Refused (the identity) at n = capacity.
- **Recede** at the head: the M links before the head and the M beads ending at the head
  leave, and the bead M links before the head becomes the head. At the tail: the M links
  after the tail and the M beads starting at the tail leave, and the bead M links after the
  tail becomes the tail. n falls by one. Allowed only when the cycle that holds the worm spans
  two particles or more, `next[p_h] ≠ p_h`.

**Validity of recede.** If the worm's cycle spans k ≥ 2 particles, the open chain from tail
to head has kM - g ≥ 2M - g > M links, so the M removed links are present, the M removed beads
do not include the other end, and the shorter chain keeps (k - 1)M - g ≥ M - g ≥ 1 links. If
k = 1, removing M links would remove the worm itself; that transition is Remove's. An advance
from a cycle of k gives one of k + 1 ≥ 2, so every advance can be receded, and a recede from
k gives k - 1 ≥ 1 particles, from which the advance is always proposed below the capacity: the
two are each other's inverse at the same end. Their selection probability,
(1/4) · 1/(K + 1), is the same in both directions, because K depends on the state only through
m̄, which no move of an open worm changes.

**Storage.** M consecutive beads of a chain lie on M distinct slices, so they fill one
worldline's worth of storage, spread over the two particles whose chain they cross. Let
(a, σ - 1) be the bead before the first added or removed one, σ ∈ 2..M + 1: the head for an
advance at the head, the bead before the tail at the tail. Advancing inserts a particle
q = n + 1 after a: q takes the beads, links and successor that a had from slice σ on, a takes
the first M - σ + 1 new beads on its slices σ..M, q the other σ - 1 on its slices 1..σ - 1, and
next[a] = q (`splice_worldline!`). Receding is the inverse (`excise_worldline!`): a takes the
beads and successor of b = next[a] from slice σ on and b leaves; the last particle then takes
b's label (`relabel_last!`, as in Remove). A worm head among the moved beads keeps its
position in the chain and changes its label with them. Only labels change besides the added
or removed beads, so by the lumping of §12.8 the pair is unique in both directions on
configurations of unlabelled worldlines: from any labelled member of a class the advance with
a given walk reaches one member of the target class, and the recede from any member of that
class reaches one member of the first.

**Acceptance.** The G weight of n stored worldlines is e^{βμn} C(n) × (the product over present
beads and links), and C(n + 1)/C(n) = n/(n + 1), the only n-dependence of C (§12). The added
links carry Π ρ_T(τ), which the walk proposes with exactly that density (§1, §12.2), so with
the potential and pair action of the M new beads and links,

    A_advance = min(1, e^{βμ} n/(n + 1) · e^{-τΣV_new + Σu_new}),
    A_recede  = min(1, e^{-βμ} n/(n - 1) · e^{τΣV_removed - Σu_removed}),

with n the stored worldlines before the step and V the bead potential of the action (W under
`TakahashiImada`, §17). Neither w nor m̄ enters: both are the same before and after. Σu runs
over the pairs of a new link with every present link on its slice, other links of the open
cycle included; two new links never share a slice. The factor n/(n + 1) is that of C, not a
labelling factor: in labelled weights the extra 1/(n + 1) of the 1/n! of §12.8 cancels against
the n + 1 labels the new worldline could take.

**Interaction with the other worm moves.** Each component of the mixture keeps detailed
balance with respect to the same extended target, so the order and weights of the moves do
not matter. Insert and Remove (`OpenClose`) connect Z and G configurations whose worm is a
worldline of its own, and a whole-worldline step connects G configurations of n and n ± 1
that differ by a segment of M links of the worm's cycle; the transitions are disjoint, and an
advance at the tail of an own worldline produces a cycle of two, not an Insert. The capacity
restricts the target to n ≤ capacity in both sectors, and a refused advance is the identity,
as a refused insert is (§12.8). The canonical ensemble keeps K choices of k and draws the
same random numbers as before.

**Validated by** `test/moves/detailed_balance_grand_canonical.jl` ("AdvanceRecede by whole
worldlines": ⟨N⟩, κ_T and the energy of ideal, Takahashi-Imada and interacting bosons, with
the shift each dropped factor causes) and `test/moves/grand_canonical.jl` (`check_invariants`
after every step, which a wrong relabelling fails).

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

W belongs to closed paths; `measure!` samples it in the Z sector only.

**Exact reference.** For ideal bosons a cycle of k particles is one free path of length kβ.
A twist φ of the boundary condition along one coordinate multiplies a path of winding W by
e^{iφW} and shifts the momenta of that coordinate to (2πm + φ)/L, so

    z_k(φ) = [Σ_m exp(-kβλ((2πm + φ)/L)²)] · [Σ_m exp(-kβλ(2πm/L)²)]^{d-1}

and the canonical recursion Z_n(φ) = (1/n) Σ_k z_k(φ) Z_{n-k}(φ) gives the characteristic
function ⟨e^{iφW_a}⟩ = Z_N(φ)/Z_N(0). Its Fourier coefficients are the probabilities P(W_a).
For one particle this is P(W) ∝ exp(-W²L²/(4λβ)), the Poisson resummation of z_1(φ). Free
links are exact at any M (§1), so the reference does not depend on M
(`free_boson_winding` in `test/helpers/references.jl`).

**Validated by** `test/scenarios/free_bosons_periodic.jl` (⟨W²⟩ and P(W) of up to four
bosons with every move set, down to boxes where the images ±2 of a link carry weight; the
images ±1 alone fail by eight times the tolerance) and `test/observables/winding.jl` (integer
and image-averaged samples, invariance under `Displace`, and the reported range).

## 14. Winding superfluid fraction (`WindingSuperfluidFraction`)

Let the walls of the box move with a small velocity v. The normal component follows them
and the superfluid stays at rest, so the superfluid fraction is the part of the mass that
does not respond: ρ_s/ρ = (∂²F_v/∂v²)/(Nm) with F_v the free energy in the frame of the
walls (Pollock and Ceperley, Phys. Rev. B 36, 8343 (1987)). In that frame the density matrix
is the one at rest with a phase: a path that ends at an image of its start, displaced by
LW, carries the factor e^{i m v·LW/ħ}. Hence

    e^{-β(F_v - F_0)} = ⟨e^{i m v·WL/ħ}⟩ ,    β (F_v - F_0) = (m²L²/2ħ²) ⟨(v·W)²⟩ + O(v⁴)

and, with ⟨(v·W)²⟩ = v²⟨W²⟩/d for a cubic box and λ = ħ²/2m,

    ρ_s/ρ = m L² ⟨W²⟩ / (ħ² β d N) = L² ⟨W²⟩ / (2 d λ β N)

with W the winding vector of §13. This is the docstring of `WindingSuperfluidFraction`. W enters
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

**Local superfluid density.** Draeger and Ceperley (Phys. Rev. Lett. 90, 065301 (2003))
split the area estimator of a droplet (§15) by where the paths carry it,
ρ_s(r) ∝ ⟨A A(r)⟩ with A(r) = ½ Σ_k r_k × r_{k+1} δ(r - r_k), each term placed at its first
bead. The winding estimator splits the same way, and we derive that split here; it is the
winding analogue of their area form, not a formula of their paper. Write LW = Σ_l X_l as the
sum of the link displacements X_l, each link placed at its first bead r_l. The phase of the
moving frame is then a sum over links, and the part of ∂²F_v/∂v² that a link at r carries is
the correlation of its displacement with the total winding:

    ρ_s(r) = (m L/(ħ²β d)) ⟨W · Σ_l X_l δ(r - r_l)⟩ = (L/(2dλβ)) ⟨W · Σ_l X_l δ(r - r_l)⟩ ,

with ∫ρ_s(r) dr = L²⟨W²⟩/(2dλβ) = N ρ_s/ρ, the global fraction of the box times N. As for
W², the image of each link is summed over given the beads. The links are independent given
the beads, so with μ_a = E[W_a | X] and the image moments ⟨X_la⟩, Var(X_la) of §13,

    L E[W_a X_la | X] = Σ_m E[X_ma X_la | X] = L μ_a ⟨X_la⟩ + Var(X_la) ,

because E[X_m X_l] = ⟨X_m⟩⟨X_l⟩ for m ≠ l, and Σ_m ⟨X_ma⟩ = L μ_a. Each sample adds
Σ_a (L μ_a ⟨X_la⟩ + Var(X_la))/(2dλβ) for every link to the bin of its first bead, and 1/M
for every bead to the density of the same bin. Summed over the links the first is
Σ_a (L²μ_a² + Σ_l Var(X_la))/(2dλβ) = L² E[W² | X]/(2dλβ), N times the global sample, and
the second is N; this holds in every configuration, to rounding, since Σ_l ⟨X_la⟩ is L μ_a
up to the rounding of the minimum-image sum. `WindingSuperfluidFraction(s, Cells(nbins))`
accumulates both, with the global sample taken from the same sums in the same order as
`WindingSuperfluidFraction(s)`, and `distribution` returns their ratio,
ρ_s(r)/ρ(r), on the grid of `Density`: the local fraction weighted by the density and
averaged over the box is the global fraction. In a box where no link has image weight,
⟨X_la⟩ = Δ_la, the variances vanish and μ is the integer winding W⁰, and the weight of a
link is L W⁰·Δ_l/(2dλβ).

Placing a link at its first bead is a convention, as for the area estimator of §15: placing
it at its second bead, or at its midpoint, changes the profile on the scale of a link and
leaves its integral. The local values can be negative. In a uniform system the profile is
flat at the global fraction by translation invariance, which the reference of free bosons
tests. Under the Takahashi-Imada action (§17) the beads are binned at the shifted positions
that `Density` reads, so the sum rule with `Density` holds there as well; the global fraction
needs no correction under that action, and the order in τ of the local profile is not
established.

**Exact local reference.** For one particle on a ring of length L in a potential V(x), the
transfer matrix T(x, y) = e^{-τV(x)/2} ρ_T(x, y) e^{-τV(y)/2} of §11, with the link weighted
by its displacement X = y - x + nL in each image, T₁, or by X², T₂, gives

    L E[W X_l δ(x - x_l)] = [T₁ Σ_{a=0}^{M-2} T^a T₁ T^{M-2-a} + T₂ T^{M-1}](x, x)/Z ,

the first term pairing link l with every other link and the second with itself. The M links
are equivalent, so ρ_s(x) = M L E[W X_l δ(x - x_l)]/(2λβ), and the bead density is
T^M(x, x)/Z.

For N ideal bosons the permutation splits into cycles, and a cycle of k particles is one ring
of kM links with the transfer matrix T. Given the permutation the cycles are independent, and
the winding of a cycle has zero mean, since reversing that cycle alone keeps the weight and
changes the sign of its winding. Hence a link correlates only with the winding of its own
cycle: E[W · X_l δ(x - x_l)] = E[W_c · X_l δ(x - x_l)] for the cycle c of link l, where the
cross terms E[W_{c′}] E[X_l δ(x - x_l)] vanish. For one cycle of k particles the correlation
of its winding with a link at x is G_k(x)/L, with

    G_k(x) = [T₁ Σ_{a=0}^{kM-2} T^a T₁ T^{kM-2-a} + T₂ T^{kM-1}](x, x) ,

and the canonical cycle expansion, Z_n = (1/n) Σ_k Tr(T^{kM}) Z_{n-k}, weights the cycles of
length k by Z_{N-k}/Z_N, as it weights the bead density of one slice,
ρ(x) = Σ_k Z_{N-k} T^{kM}(x, x)/Z_N. Each cycle of k particles has k links on each of the M
slices, so

    ρ_s(x) = (M/(2λβ)) Σ_{k=1}^N Z_{N-k} G_k(x)/Z_N ,

which for N = 1 is the formula above. Its integral is N times the global fraction, and with
V = 0 it reproduces the momentum sum of §13 for N = 1, 2 and 3 and a flat profile, to 10⁻¹⁰.
On a grid the sums converge faster than any power of the spacing, and the bin integrals are
exact for the band-limited interpolant (`winding_profile` and `bin_average` in
`test/helpers/transfer_matrix.jl`). With one particle the profile cannot tell the links of
different particles apart; with several it can.

**Validated by** `test/scenarios/free_bosons_periodic.jl` (the global and local fraction of
ideal bosons, with image weight on every link, where the squared nearest-image winding would
read 0.686 for one particle), `test/scenarios/lattice_ring_superfluid.jl` (the local fraction
on a ring with two wells against the exact profile) and `test/observables/winding.jl` (the
prefactor, the rejection of a trap, and the sum rule with `Density` configuration by
configuration).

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

**Validated by** `test/scenarios/harmonic_trap_rotation.jl` (one to three particles in two
and three dimensions) and `test/observables/rotation.jl` (accepted systems, one bin, and
independence of the box).

## 16. Error estimate and effective sample size (`estimate`)

The samples x₁ … xₙ of an observable are correlated. With sample variance σ² and integrated
autocorrelation time τ_int (in samples), the variance of their mean is

    Var(x̄) = (σ²/n) · s,    s = 1 + 2 Σ_{k≥1} (1 - k/n) ρ(k) ≈ 2τ_int,

where ρ is the normalised autocorrelation and s the statistical inefficiency. Blocking
(Flyvbjerg and Petersen, J. Chem. Phys. 91, 461 (1989)) averages blocks of 2^(l-1) samples:
once a block is much longer than τ_int, the block means are independent and the naive
standard error of the k block means, √(σ_l²/k), reaches the plateau √Var(x̄). `estimate`
takes the largest naive error over the levels with at least 32 blocks, level 1 included.

The effective sample size is the number of independent samples with the same error,

    n_eff = σ²/error² = n/s,

between 0 and n because error ≥ σ/√n. A run not longer than a few τ_int reaches no plateau;
its largest level has 32 to 63 blocks, each about as long as the run divided by that number,
and its error is the error of 32 to 63 nearly independent block means at most. Its n_eff is
therefore near 32 to 64, whatever the true s, while a converged run reports n/s. A small
n_eff is the signal that the error cannot be trusted; it is not a correction of the error.

Every level accumulates deviations from the first sample, so the variances carry no
cancellation between a large mean and small fluctuations, and a constant series has the
variances 0 exactly. There n_eff is defined as 0: the run holds no information about its
error, and the error 0 is not a perfect measurement.

A ratio of two averages, R = ⟨a⟩/⟨b⟩ (§15), takes the error of the linearised series
(a - R b)/⟨b⟩ by the same blocking, with Var(a - R b) = Var(a) - 2R Cov(a, b) + R² Var(b) at
each level. Its n_eff is σ²/error² of that series, the same definition: the error of R and
its n_eff describe one series, and with a constant b they are exactly those of a/b.

**Validated by** `test/observables/estimate.jl` and `test/observables/calibration.jl`: the
pulls are calibrated where n_eff is a few hundred, and far too wide where it is below 40.

**Errors of a histogram (`distribution`).** Every point of a histogram or profile is a ratio
of two averages, Rᵢ = ⟨aᵢ⟩/⟨bᵢ⟩: the samples of a bin over a normalisation that is the sample
count (`Density`, `ParticleNumber`), the total of the histogram per sample
(`PairDistance`, `PermutationCycles`, `WindingNumber`), the count or the particle number of
the closed samples (`GreensFunction`, `OneBodyDensityMatrix`, §12.7), or a density of the same
bin (the local superfluid fractions, §14 and §15). The error of Rᵢ is that of the linearised
series (aᵢ - Rᵢ bᵢ)/⟨bᵢ⟩, as above. Blocking every point at every level would cost a push per
point and sample, whether or not the sample reached the point, and 160 numbers per point. The
histogram is instead summed into 64 consecutive blocks of equal length: when all are complete,
neighbours are merged in pairs and the length doubles (batch means with a doubling block
length). The run then ends with k complete blocks, 32 ≤ k ≤ 63, each of m = n/k samples, and
a block being filled, of length f m with 0 ≤ f < 1. With Aᵢₗ and Bᵢₗ the sums of block l, Rᵢ
the ratio of the sums over every sample and zₗ = Aᵢₗ - Rᵢ Bᵢₗ, the zₗ sum to zero over all
blocks. Once m is much longer than τ_int, zₗ is independent across blocks with variance
proportional to the block length, σ_b² for a complete block and f σ_b² for the one being
filled, and

    σ_b² ≈ [Σ_{l ≤ k} zₗ² + z_{k+1}²/f] / (k' - 1),    error(Rᵢ)² = (k + f) σ_b² / (Σₗ Bᵢₗ)²,

with k' = k + 1 blocks when f > 0 and k' = k otherwise: the weighted variance of k' block
sums of known relative lengths, about their mean, which is zero. The mean and the error rest
on the same samples: dropping the block being filled from the error alone would report a
point reached only there with error zero. A block being filled that is shorter than τ_int
has a variance below f σ_b², so its weight 1/f overstates its spread, never understates it.
This is the coarsest level of the blocking above, the one with 32 to 63 blocks, which the
blocked error of a scalar also includes in its maximum: once n/k is much longer than τ_int the
block means are independent and the pulls follow Student's t with k - 1 degrees of freedom,
of variance (k - 1)/(k - 3), 1.03 to 1.07, or about k degrees of freedom with a block
being filled. A sample costs its additions to the current block
and nothing else, so the hot path is that of a histogram of means; merging costs 64 histograms
once per doubling. The run cannot tell from the block means alone whether n/k exceeds τ_int,
so no effective sample size is reported per point; the scalar `estimate` of the same chain
states it. A point whose denominator sums to zero, a bin no sample reached, reports zero
with error zero.

Validated by `test/observables/distribution_errors.jl`: the pulls are calibrated, while
the error of independent samples is far too small.

**A function of several points (jackknife).** The largest eigenvalue of `RegionDensityMatrix`
(§12.7) is a nonlinear function f(R) of all points. Its error comes from the same k complete
blocks by the delete-one-block jackknife: θ₍ₗ₎ = f(R₍ₗ₎) with R₍ₗ₎ the ratios of the other
k - 1 blocks, error² = (k - 1)/k Σ_l (θ₍ₗ₎ - θ̄)², and the bias-corrected estimate
k f(R) - (k - 1) θ̄. The samples of the block being filled are left out, so that every block
deleted is of the same length. For f = Rᵢ the error agrees with the batch-means error above to
first order. Validated by the mean square pull of the jackknife errors of 24 replicas in
`test/observables/region_density_matrix_cells.jl` and `region_density_matrix_shells.jl`, 0.6 to 1.6 per case.

**Sampling interval (`sampling_interval`).** Let a stationary series have variance σ² and
autocorrelation ρ(t) = e^{-t/τ} at a lag of t steps, and let it be sampled every k steps over
a run of T steps, n = T/k samples. The samples form a series with lag-one correlation
r = e^{-k/τ}, whose mean has the variance

  Var = (σ²/n) (1 + r)/(1 - r) = σ² (k/T) coth(k/2τ).

A step costs one unit and a sample c units, so the run takes T(1 + c/k). The product of
variance and run time, the inverse efficiency, is

  F(k) = σ² (1 + c/k) k coth(k/2τ) = σ² (k + c) coth(k/2τ).

For k ≪ τ, coth(k/2τ) ≈ 2τ/k + k/6τ, so F ≈ σ²(2τ + 2τc/k + k²/6τ + ...): the cost of the
samples falls as c/k and the information lost between them grows as k². Setting the
derivative to zero gives k³ = 6cτ², so k* = (6cτ²)^{1/3}, valid while k* ≪ τ, that is
c ≪ τ/6. For k ≫ τ the samples are independent and F ≈ σ²(k + c) grows with k: when a
sample costs more than the autocorrelation time, k* is of order τ ln(c/τ). F has a single
minimum on k ≥ 1 below c + 20τ, which a ternary search over the integers finds.

`thermalise!` estimates τ as the integrated autocorrelation time of the thermodynamic
energy, P/(2 n_eff) for n_eff effective samples (above) over the P steps of its second half,
and takes c as one sweep, S = N M/m for the default window m: an observable that reads the
whole configuration evaluates the terms of every bead once, as S steps of the window moves
do. An error of a factor of two in c moves k* by 2^{1/3}, and F is flat near its minimum: for
the helium case of ADR 0079, c = 66 and τ = 2600 steps, F(2k*)/F(k*) = 1.04 and
F(k*/2)/F(k*) = 1.03. One sample of the energy there costs about 19 steps, measured from
its share of the profile at k = 10, so taking c as one sweep places k at 1.5 times the
optimum of the true cost, 0.6 % above the minimum.

## 17. Fourth-order action (`TakahashiImada`)

The primitive action of §1 comes from exp(-τH) ≈ exp(-τV/2) exp(-τT) exp(-τV/2) with
T = -λ∇², which leaves an error of order τ² in every observable. The cost of every move and
observable is linear in M, so a higher order in τ buys speed directly.

**Commutator.** For a local potential, [V, [T, V]] = 2λ|∇V|².

**Takahashi–Imada.** Replacing V by the effective potential

    W_τ(x) = V(x) + (τ²λ/12) |∇V(x)|²

in the primitive action makes the partition function correct to order τ⁴:
Tr[(exp(-τT) exp(-τW_τ))^M] = Z + O(τ⁴). Only the potential term of π changes, so every
move of §4 to §6 and §12 is unchanged with V replaced by W_τ, and so is the potential cache.

For N particles V is the total potential energy Σ_p V(x_p) + Σ_{p<q} U(x_p - x_q) and the
gradient is taken with respect to all coordinates:

    W_τ = V + (τ²λ/12) Σ_p |F_p|²,    F_p = ∇V(x_p) + Σ_{q≠p} ∇U(x_p - x_q)

With a pair potential the correction is a sum of squared total forces, so it is not a sum
over pairs: moving one bead changes F_q of every particle on its slice. Without a pair
potential, or with a pair-product action in place of U (§10), F_p = ∇V(x_p).

The factorisation is fourth order for the trace only: a plain average of an observable over
the chain is still second order. Every estimator below is a derivative of ln Z with respect
to a parameter or a source, taken on the fourth-order Z, and is therefore fourth order.
They are written for one particle in an external potential, with g = ∇V and G = |∇V|², so
W_τ = V + (τ²λ/12) G; with a pair potential g becomes the total force F_p above and G the
sum Σ_p |F_p|².

*Thermodynamic energy.* E = -∂ ln Z/∂β at fixed M as in §8, with
∂(τW_τ)/∂τ = V + (τ²λ/4) G:

    E = ⟨ dN/(2τ) - Σ⟨|Δ + nL|²⟩/(4λτ²M) + (1/M) Σ [V + (τ²λ/4) G] - (1/M) Σ ∂_τ u ⟩

The kinetic term, the image average of §8, and the pair term are those of §8 and are not
changed by the factorisation, which acts on the bead factors alone.

*Virial energy.* The identity of §9 holds for any potential term, here W_τ: the link part
of r·∇S is that of §9 and the bead part is τ r·∇W_τ. Eliminating the kinetic term from the
thermodynamic estimator as in §9 gives

    E = ⟨ (1/M) Σ [V + (τ²λ/4) G + ½ r·∇V + (τ²λ/12) r·Hg] - Σ_links Σ_a X_a/(4λτ²M) ⟩

where H is the Hessian of V and ∇G = 2Hg. It needs r·Hg from the potential: k²|r|² for the
trap. Its expectation equals that of the thermodynamic estimator exactly, as in §9. As in §9
it needs a confining potential, and the pair term of §9 is unchanged where a pair virial
exists. With a pair potential the squared force is that of the whole slice, and the estimator
has the extra term derived under "Total force of a pair potential" below.

*Coarse links.* The image treatment of §8 and §9 is a property of the link factors ρ_T and
the factorisation one of the bead factors, so the two compose without a cross term: the
kinetic term of the thermodynamic estimator and the excess X of the virial estimator are
those of the primitive action, and the bead terms are the ones above. Tested on a ring
where the other images of the links change the exact energy by 0.144 (below).

*Potential and kinetic energy.* With the source ηV, W_τ gains η[V + (τ²λ/6) G], so

    ⟨V⟩ = ⟨ (1/M) Σ [V + (τ²λ/6) G] ⟩,    ⟨T⟩ = E - ⟨V⟩ - ⟨U⟩

*One-body position observables* (density, moments). With the source ηA(x), W_τ gains
η[A + (τ²λ/6) g·∇A] + O(η²), so ⟨A⟩ = ⟨A + (τ²λ/6) g·∇A⟩. To the same order this is A at
the shifted bead

    x̃ = x + (τ²λ/6) ∇V(x)

so a histogram is fourth order when it bins x̃ instead of x, with no extra variance. The
source enters the bead factors only, so the estimator holds unchanged when the links reach
across the box (§1): the images a link takes do not appear in it. The shifted bead is
wrapped into the box, which is exact for an observable that is periodic in the box (a
density histogram, a function of the minimum-image pair separation); for one that is not,
such as a moment about the centre of a trap, it needs the shifted beads to stay inside the
box, as the virial estimator needs of the beads themselves.

*Two-body position observables* (pair distance, pair distribution). The source
η Σ_{p<q} B(x_p - x_q) is a potential, and the cross term of |∇_p(ΣV + ηΣB)|² is
(τ²λ/6) η Σ_{p<q} (g_p - g_q)·∇B. Hence B is taken at x̃_p - x̃_q: the same shifted beads.

*Permutation statistics* (cycle lengths, exchange fraction). Z = Σ_σ Z_σ with
Z_σ = Tr[P_σ exp(-βH)], and P_σ commutes with every factor, so each Z_σ is fourth order.
The fraction of configurations with a given cycle structure is Z_σ/Z and needs no
correction.

*Winding number and superfluid fraction in the periodic box.* The winding sectors are a
decomposition of the trace by the topology of the paths, Z = Σ_W Z_W, which the
factorisation does not touch, so ⟨W²⟩ needs no correction.

*Area estimator of the superfluid fraction in a trap.* A rotation adds -ωL_z to T. As
[L_z, V] is a function of position, [V, [L_z, V]] = 0 and W_τ does not depend on ω, so the
area estimator keeps its form.

*Specific heat.* With ε the thermodynamic estimator above, C = β²[⟨ε²⟩ - ⟨ε⟩² - ⟨∂ε/∂β⟩] and
∂ε/∂β = (1/M) ∂ε/∂τ at fixed positions:

    ∂ε/∂τ = -dN/(2τ²) + Σ|Δ|²/(2λτ³M) + (τλ/2M) Σ G - (1/M) Σ ∂²_τ u

*G-sector observables* (one-body density matrix, Matsubara Green's function). These are
matrix elements between different end points, not traces, so the factorisation gives them
to order τ² only. The worm moves still sample the Z sector of the fourth-order π exactly.

*Interface.* The action and the estimators need from a potential V and its gradient g at
the same point, and the virial estimator also the Hessian H. The first is one call,
`potential_and_gradient!`, which writes g and returns V: for the optical lattice both are
sums over the same phases kⱼ·x, so one pass of `sincos` over the beams gives the
amplitudes and their gradients together. A bead under the action then costs one evaluation
of the beams, as under the primitive action. The Hessian is `hessian!`, the full d × d
matrix, from which the estimator forms r·Hg. A potential declares the two with
`has_gradient` and `has_hessian`; `System` checks the first and `VirialEnergy`
the second at construction, so a missing derivative is an `ArgumentError` there.

**Total force of a pair potential.** With a pair potential U in the primitive approximation
(`HarmonicInteraction`) the potential term of slice j is

    τ [ Σ_p V(x_p) + Σ_{p<q} U(x_p - x_q) ] + τ (τ²λ/12) Σ_p |F_p|²,
    F_p = ∇V(x_p) + Σ_{q≠p} ∇U(x_p - x_q)

The first bracket is the primitive action as it stands: V per bead and the pair potential
as the link action -τ/2 (U(r) + U(r′)) of §10. The last term is new. Expanding the square
gives products ∇U(x_p - x_q)·∇U(x_p - x_r) of three particles, so it is a function of the
whole slice and neither a sum over beads nor a sum over pairs of links. The separation
x_p - x_q is taken at its minimum image, as in the pair action.

*In the G sector.* π_G is a choice (§12), and the choice here is that the force term of a
slice runs over its present beads: an absent bead exerts no force and carries none, and the
head and the tail are present beads like any other. In the Z sector every bead is present
and the term is the one above.

*Moves.* Every move of §4 to §6 and §12 changes a set of beads: it moves them (Displace,
Reshape, Permute, Swap), creates them (closing a worm, advance, inserting a worldline or
advancing by a whole worldline of §12.8 and §12.10) or removes them (opening a worm, recede,
removing a worldline or receding by a whole one). Its acceptance gains the factor

    exp( -τ (τ²λ/12) Σ_j [ Σ_p |F_p|²_new - Σ_p |F_p|²_old ] )

over the slices j of those beads, with both sums over the beads present on the slice before
and after. Nothing else changes: the proposals do not depend on the potential term, and a
relabelling of particles (the exchanged tails of Permute and Swap) leaves a sum over the
beads of a slice as it is. A window is shorter than M, so a move meets each slice once, with
one changed bead, or two for Permute; Displace changes the beads of one cycle on every
slice. A whole worldline of M beads adds or deletes one bead on every slice, so every slice
of an insertion, a removal or a whole-worldline step enters the factor with the bead of the
new particle N + 1 (or of the particle that leaves) as the one changed bead. The labels play
no role: the force term is a function of the set of positions of a slice, so the relabelling
of §12.8 leaves it as it is.

*End regrowth.* The estimators of §12.7 that redraw the head and the tail from the free link
weigh a candidate end by its conditional weight, the weight of the configuration as a function
of that bead. The end is a bead of its slice, so the weight carries the force term of §17
for that slice with the candidate at its place, besides V and the pair action of its link.

*Estimators.* As stated above, with g → F_p and G → Σ_p |F_p|²: the thermodynamic energy
takes (τ²λ/4) Σ_p |F_p|² per slice, and `Density` and `PairDistance` read the bead of
particle p at x_p + (τ²λ/6) F_p. The virial estimator needs the scaling derivative of
Σ_p |F_p|², the next paragraph.

*Virial energy.* The identity of §9 holds for any potential term, here the slice term
τ 𝒱_j + τ c Φ_j, with 𝒱_j = Σ_p V(x_p) + Σ_{p<q} U(x_p - x_q) the total potential energy of
slice j, c = τ²λ/12 and Φ_j = Σ_p |F_p|² = |∇𝒱_j|², since F_p = ∂𝒱_j/∂x_p. The link part of
Σ r·∇S is that of §9, and the slice part is τ D𝒱_j + τ c DΦ_j with D = Σ_p x_p·∇_p the
scaling of the 3N-vector of the slice. With H the Hessian of 𝒱_j, ∇Φ_j = 2H F, so

    DΦ_j = 2 Σ_{p,q} x_p·H_pq F_q.

The blocks are H_pp = ∇∇V(x_p) + Σ_{q≠p} ∇∇U(r_pq) and H_pq = -∇∇U(r_pq) for p ≠ q, with
r_pq = x_p - x_q at its minimum image (under the conditions of §9), and ∇∇U is even in r.
Collecting the pair terms,

    Σ_{p,q} x_p·H_pq F_q = Σ_p x_p·∇∇V(x_p) F_p + Σ_{p<q} r_pq·∇∇U(r_pq)(F_p - F_q) ≡ Q_j

because x_p·∇∇U F_p + x_q·∇∇U F_q - x_p·∇∇U F_q - x_q·∇∇U F_p = r_pq·∇∇U (F_p - F_q). For
an isotropic U the Hessian acts on its argument as ∇∇U(r) r = U″(r) r, so
r_pq·∇∇U(r_pq) w = U″(r_pq) r_pq·w: one scalar, `pair_hessian(U, rr)`, per pair. The
elimination of the kinetic term from the thermodynamic estimator, as in §9, uses
Σ_j [τ D𝒱_j + τ c DΦ_j]/(2τ) = Σ_j [½ D𝒱_j + c Q_j] and gives

    E = ⟨ (1/M) Σ_j [ 𝒱_j + (τ²λ/4) Φ_j + ½ D𝒱_j + (τ²λ/12) Q_j ] - Σ_links Σ_a X_a/(4λτ²M) ⟩

with D𝒱_j = Σ_p x_p·∇V(x_p) + Σ_{p<q} r_pq·∇U(r_pq) as in §9, which is the bead term
V + ½ x·∇V and the pair term U + ½ r·∇U (`pair_virial`) of the primitive action. The term
(τ²λ/4) Φ_j is that of the thermodynamic estimator, and Q_j the new one: with a pair potential
the force in Q_j is the total force F_p, not ∇V(x_p), and the pair Hessian enters. Without a
pair potential Q_j = Σ_p x_p·∇∇V ∇V and the estimator is the one above. For the harmonic trap
(k = 1) and U = κ r²/2, ∇∇V = 1 and U″ = κ. The estimator is exact at finite M, its
expectation equal to that of the thermodynamic estimator. It needs `hessian!` of the potential
and `pair_hessian` of the pair potential, and the box conditions of §9.

The estimator is evaluated per slice from the cached forces, and its cost is N Hessians of V
and N(N - 1)/2 pair Hessians per sample, with the same pair loop as the pair virial of §9
and as the forces of a slice.

*Exact reference.* For N particles in the trap V = k r²/2 with U = κ r²/2,
Σ_{p<q} |x_p - x_q|² = N Σ_p |x_p|² - N² |X|² with the centre of mass X. The potential
energy is diagonal in the centre of mass, at ω² = k, and in the N - 1 other modes of a
slice, at ω′² = k + Nκ, and F_p = ω′² x_p - Nκ X is diagonal in the same modes. Each mode is
therefore an oscillator under the action with its own scale 1 + τ²λω²/6. A permutation acts
within the slice and leaves X alone, so the centre of mass is a closed ring of M beads under
every permutation, and N bosons are N ideal bosons in a trap of frequency ω′ with the
centre-of-mass mode replaced: the cycle fractions are those of the ideal bosons at ω′, and
the energy is theirs plus E(ω) - E(ω′) of one ring of M beads per dimension. For three
bosons at β = 4, κ = 2 the exact energy converges as τ⁴ (order 3.99 between M = 64 and 128).
Three particles are the smallest system in which F_p holds two pair terms.

*Cost.* The force term of a slice costs N evaluations of ∇V and N(N - 1)/2 of ∇U, against
N pair actions for a changed link. A move that changes one bead of a slice does not
re-evaluate them: the forces of the other beads change by the pair gradient of the moved bead
at its old and new position, F_q′ = F_q + ∇U(x_q - x_p′) - ∇U(x_q - x_p), and F_p′ is
evaluated afresh, so the change of Σ|F|² costs 2N pair gradients and one evaluation of ∇V
(ADR 0068). The forces of every slice are cached for this. An accepted move marks the slices it
changed as stale and the next read of one recomputes it from the positions, so that the cache
never differs, bit for bit, from the value recomputed from the positions.

**Chin action.** A genuine fourth-order factorisation (Chin and Chen 2002; Sakkos,
Casulleras and Boronat 2009) splits one step into three kinetic links of lengths t₁τ, t₁τ,
2t₀τ with potential weights v₁, v₂, v₁ and commutator terms in the potential, with
t₁ = 1/2 - t₀, v₁ = 1/(6(1 - 2t₀)²), v₂ = 1 - 2v₁ and
u₀ = [1 - 1/(1 - 2t₀) + 1/(6(1 - 2t₀)³)]/12. Its beads are of three kinds and its links of two
lengths, so the bridge sampler, the permutation weights, the worm moves and every observable
would depend on the slice index.

**Exact comparison.** For the harmonic oscillator every factor is a Gaussian, and
Z = 1/√(-det(Sᴹ - 1)) with S the product of the 2 × 2 shear matrices of one step. With
ħ = m = ω = 1 the beads needed for a given relative error of the energy are

| β | error | primitive | Takahashi–Imada | Chin (t₀ = 0.1215, a₁ = 0.33) | Chin (t₀ = 0.0724, a₁ = 0) |
|---|---|---|---|---|---|
| 2 | 10⁻³ | 21 | 4 | 3 | 6 |
| 2 | 10⁻⁵ | 203 | 10 | 6 | 18 |
| 10 | 10⁻³ | 112 | 16 | 12 | 27 |
| 10 | 10⁻⁴ | 354 | 29 | 18 | 48 |
| 10 | 10⁻⁵ | 1118 | 52 | 27 | 84 |

(Chin counts all three kinds of bead.) The measured order is 2.00 for the primitive action
and 4.00 for Takahashi–Imada and for the Chin action at generic parameters; the first Chin
column is the parameter set tuned for the oscillator.

For ⟨x²⟩ at β = 10 the plain average is second order under all three, also under Chin when
taken at one kind of bead, because no bead sits at the symmetric point of its step. The
shifted-bead estimator under Takahashi–Imada is fourth order and reaches 10⁻³ with 8 beads,
against 112 for the primitive action.

**Exact checks of the estimators.** Each line is the relative error against the exact
value for harmonic systems at M = 8 and M = 32, and the order measured between M = 32 and 64
(β = 10 unless stated):

| quantity | action and estimator | M = 8 | M = 32 | order |
|---|---|---|---|---|
| specific heat | primitive | 2.6·10² | 2.6·10¹ | 1.96 |
| specific heat | Takahashi–Imada, formula above | 4.7·10¹ | 2.8·10⁻¹ | 3.97 |
| ⟨x⁴⟩ | Takahashi–Imada, plain average | 3.9·10⁻¹ | 3.2·10⁻² | 1.98 |
| ⟨x⁴⟩ | Takahashi–Imada, shifted bead | 1.5·10⁻³ | 5.5·10⁻⁷ | 5.80 |
| exchange probability of two bosons, β = 2 | primitive | 8.1·10⁻⁴ | 5.1·10⁻⁵ | 2.00 |
| exchange probability of two bosons, β = 2 | Takahashi–Imada, no correction | 1.7·10⁻⁶ | 6.6·10⁻⁹ | 4.00 |
| ⟨r²⟩ of a harmonically bound pair, κ = 2 | total force, shifted beads | 3.2·10⁻² | 3.0·10⁻⁵ | 5.87 |
| ⟨r²⟩ of the same pair | trap corrected, pair primitive | 2.7·10⁻¹ | 4.1·10⁻² | 1.90 |
| energy of the same pair | trap corrected, pair primitive | 4.0·10⁻¹ | 5.4·10⁻² | 1.91 |
| moment of inertia, rotating 2D trap, β = 4 | primitive | 4.3·10⁻² | 2.7·10⁻³ | 2.00 |
| moment of inertia, rotating 2D trap, β = 4 | Takahashi–Imada, W independent of ω | 3.5·10⁻⁴ | 1.4·10⁻⁶ | 4.00 |

The virial and potential-energy estimators agree with the derivatives of ln Z to 10⁻⁴⁴,
the working precision. The specific heat is small at β = 10, which is why its relative
errors are large; the order is what the line shows. The two "pair primitive" lines confirm
that correcting only the external potential leaves a primitive pair potential at second
order.

**Choice.** Takahashi–Imada with the estimators above. It gets most of the reduction in
beads, changes only the potential term, and keeps uniform links. It needs the gradient of
the external potential.

**Implementation.** The action is a type parameter of `System`: `Primitive` (the default,
§1) or `TakahashiImada`. One function, `bead_potential`, gives the potential term of a bead,
V for the first and W_τ for the second, and it is the only place where the two differ in
the sampler: every move calls it where §4 to §6 and §12 have V, and the potential cache
holds its values. With the primitive action the code path and the chain are unchanged bit
for bit.

What is implemented corrects the external potential only:

    W_τ(x) = V(x) + (τ²λ/12) |∇V(x)|²

- Without a pair interaction this is the whole correction and Z is fourth order.
- With a pair propagator in place of a pair potential (the contact gas, §10) W_τ is the
  whole correction as well. Split H = A + B with A = Σ_p V(x_p) and B = T + Σ_{p<q} U. The
  Takahashi–Imada argument holds for any A and B: the symmetric product has the error
  τ³(α[A,[A,B]] + β[B,[A,B]]), and since [B,[A,B]] = [H,[A,B]] - [A,[A,B]] the first
  part is a similarity transformation that leaves the trace unchanged to this order, so
  correcting A by (τ²/24)[A,[B,A]] suffices. A pair term U commutes with A (both multiply
  by a function of the positions), so [A,[B,A]] = [A,[T,A]] = 2λΣ_p|∇V(x_p)|², the
  correction W_τ already applies. For two particles the pair propagator is e^{-τB} exactly,
  and the result is fourth order. For three or more particles the pair-product form of
  e^{-τB} has an error of its own, present without the external potential and unchanged by
  the action.

  Measured for two distinguishable particles in the trap with g0 = 2 at β = 1 (deviation
  from the continuum energy 4.559055, `exact_contact_energy`):

  | M | primitive | Takahashi–Imada | Takahashi–Imada, no interaction (exact) |
  |---|---|---|---|
  | 3 | -0.0481 ± 0.0021 | (-5.8 ± 1.6)·10⁻⁴ | -3.0·10⁻⁴ |
  | 4 | -0.0241 ± 0.0024 | (-1.2 ± 1.9)·10⁻⁴ | -0.96·10⁻⁴ |
  | 8 | -0.0059 ± 0.0036 | | -0.06·10⁻⁴ |

  (Primitive: 3·10⁷ steps, table of 320 points; Takahashi–Imada: two chains of 2.4·10⁹
  steps, table of 640 points.) The primitive error falls as τ² (ratio 2.0 ± 0.2 from M = 3
  to 4, against 1.78). With the action the error at M = 3 is 1.2 % of the primitive one and
  exceeds the trap's own fourth-order error by (-2.8 ± 1.6)·10⁻⁴, 1.8 standard errors; at
  M = 4 it is zero within its error. Any τ² term is thus bounded by that excess, below 1 % of
  the primitive error, and the data agree with fourth order, as derived. Accepting the
  combination without a warning is therefore proper. The bound comes from these long runs
  only: the contact test of `test/scenarios/takahashi_imada.jl`, at 10⁷ steps, has an error
  of about 0.004 and separates the action from the primitive one, but it would also pass a
  residual τ² term of up to a third of the primitive error.
- Any other interaction is rejected at construction unless it is a pair potential with its
  gradient. An interaction is accepted when it declares `is_exact_propagator`, that its pair
  action is the exact two-body propagator (`NoInteraction`, `ContactInteraction`), or when it
  declares `has_gradient` and implements `pair_gradient` (`HarmonicInteraction`); the default
  is to refuse, so a user pair potential is not run silently at second order. A pair potential
  in the primitive approximation needs the total force F_p above: correcting the external part
  alone leaves the result at second order (the two "pair primitive" lines of the table).
  Expanded, Σ_p |F_p|² holds three-body terms ∇U(x_p - x_q)·∇U(x_p - x_r), so it fits neither
  the cache of one value per bead nor the cache of one value per pair of links, and it is
  evaluated per slice as stated under "Total force of a pair potential" above (ADR 0066,
  ADR 0068).

The estimators, by observable:

| observable | under `TakahashiImada` | order |
|---|---|---|
| `ThermodynamicEnergy` | V replaced by V + (τ²λ/4)G, from one call of `potential_and_gradient!` per bead | τ⁴ |
| `PermutationCycles` | unchanged | τ⁴ |
| `Density`, `PairDistance` | every bead read at x̃ = x + (τ²λ/6)∇V(x), wrapped into the box | τ⁴ |
| `VirialEnergy` | V + (τ²λ/4)G + ½ r·g + (τ²λ/12) r·Hg per bead, from `potential_and_gradient!` and `hessian!` | τ⁴ |

The shifted bead is exact to first order in the source, which is all a linear response
needs, and its own error is of order τ⁴: A(x̃) = A + (τ²λ/6) g·∇A + O(τ⁴). For the trap
x̃ = (1 + τ²λk/6) x and W_τ = (1 + τ²λk/6) V, so both the weight and the observables stay
Gaussian and every reference of §11 carries over with the frequency √(1 + τ²λk/6) ω. The
dependence of that frequency on τ adds (τ²λk²/6)⟨x²⟩ per coordinate to -∂ ln Z/∂β, which is
the term (τ²λ/4)G - (τ²λ/12)G of the estimator.

**Fourth order beyond the trap.** For one particle in an optical lattice, which is not
Gaussian, the exact finite-M energy is the transfer matrix on a grid
(`test/helpers/transfer_matrix.jl`): Z_M = Tr T^M with T = D K D, K the torus propagator of
one step and D = exp(-τW_τ/2) on the diagonal, and E = -Tr(T^{M-1} ∂_τT)/Tr T^M with
∂_τ(τW_τ) on the diagonal of ∂_τT. For the square lattice of depth 20 and period 2 in the
box L = 2 (one period), β = 0.8, λ = 0.05, with the grid converged to 10⁻⁸ or better:

| M | primitive | Takahashi–Imada |
|---|---|---|
| 4 | -15.708948604 | -15.409132418 |
| 8 | -15.488229900 | -15.406595987 |
| 16 | -15.427340410 | -15.406476149 |
| 32 | -15.411714665 | -15.406469422 |
| 64 | -15.407782160 | -15.406469014 |

The order from three successive M, log₂[(E_M - E_2M)/(E_2M - E_4M)], is 1.86, 1.96, 1.99 for
the primitive action and 4.40, 4.16, 4.04 for Takahashi–Imada (M = 4, 8, 16 up to 16, 32,
64). The lattice energy converges as τ⁴, as the trap's does; Takahashi–Imada at M = 8 is
closer to the limit than the primitive action at M = 64.

**Validated by** `test/scenarios/takahashi_imada.jl`: the exact energy converges with order 4
against 2 for the primitive action; the sampled energies, cycle fractions, pair distance and
density at the shifted beads agree with the exact values at M = 4 to 8, where the primitive
ones do not, in free space, with coarse links on a ring (where nearest-image links would read
the energy 0.144 too high) and in a lattice against the transfer matrix of each action.
`test/system/action.jl` checks what each action accepts and the cache of W_τ, and
`test/system/interface.jl` the gradients.

## 18. One-dimensional contact propagator (`LiebLinigerInteraction`) and hard rods (`HardRodInteraction`)

**Propagator.** Two particles with kinetic scale λ interacting by g δ(x₁ - x₂) have the
relative Hamiltonian H = -D ∂² + g δ(x), x = x₁ - x₂, D = 2λ. Across contact the derivative
jumps, ψ′(0⁺) - ψ′(0⁻) = (g/D) ψ(0) = 2κ ψ(0) with κ = g/(4λ). The Lieb-Liniger coupling of
H = -Σ∂² + 2c Σδ (λ = 1) is c = 2κ = g/(2λ). With σ = Dτ = 2λτ the free relative propagator
is ρ₀(x, x′) = exp(-(x - x′)²/(4σ))/√(4πσ), and the exact one is (Gaveau and Schulman 1986)

    ρ(x, x′) = ρ₀(x - x′) - κ ∫₀^∞ dv e^{-κv} ρ₀(|x| + |x′| + v).

Completing the square, v²/(4σ) + κv with s = |x| + |x′|,

    κ ∫₀^∞ dv e^{-κv} ρ₀(s + v) = (κ/2) e^{κs + κ²σ} erfc(s/(2√σ) + κ√σ).

With w = κ√σ, u = s/(2√σ), z = w + u and κs + κ²σ = z² - s²/(4σ), the ratio to the free
propagator is

    ρ/ρ₀ = 1 - E Q,   Q = √π w erfcx(z),   E = exp(-(s² - (x - x′)²)/(4σ)) = exp(-a),
    a = (|x||x′| + x x′)/(2σ).

E is the probability that the free relative link touches contact (reflection principle):
exp(-|x||x′|/σ) for a link that stays on one side, 1 for a link that crosses. Q is the
fraction of the touching paths that the δ reflects. Since erfcx(z) < 1/(√π z) for z > 0,
Q < w/z ≤ 1, so 0 < ρ/ρ₀ ≤ 1 at finite g: the propagator is positive and the pair action
u = ln(1 - E Q) is never positive. The geometry enters through the squared lengths alone:
2x x′ = |x|² + |x′|² - |x - x′|², so a = |x||x′|/σ when |x|² + |x′|² > |x - x′|² and a = 0
otherwise, decided without forming the small difference s² - (x - x′)² of a crossing link.

**Hard core and hard rods.** As g → ∞, κ ∫ dv e^{-κv} f(s + v) → f(s), so
ρ = ρ₀(x - x′) - ρ₀(|x| + |x′|), the image solution with a node at contact. This limit is
`HardRodInteraction(0)`; `LiebLinigerInteraction` takes finite g only, so that the hard core
has one implementation. Rods of length a exclude |x| < a. Outside the core the relative
coordinate is free, and the face of the core at |x| = a is a node, so the hard-point
solution holds in the distance to the face: for x, x′ on one side, the image of x′ in the
face at a (or -a) is ±(2a - |x′|), and

    ρ(x, x′) = ρ₀(x - x′) - ρ₀(|x| + |x′| - 2a),
    ρ/ρ₀ = 1 - exp(-((|x| + |x′| - 2a)² - (x - x′)²)/(4σ)) = 1 - exp(-b),
    b = (|x| - a)(|x′| - a)/σ,

since on one side |x - x′| = ||x| - |x′||. A link with an end inside the core, or one whose ends
lie on opposite sides, has ρ = 0: the rods can neither overlap nor pass. The side is read from
the squared lengths as for the contact interaction (|x|² + |x′|² > |x - x′|²). At a = 0, b is
|x||x′|/σ and is formed as √(|x|²|x′|²)/σ, the form of the hard point, with one rounding.
The pair action ln(1 - e⁻ᵇ) is never positive, and it enters the acceptance of every move as
the change of the summed pair action, exp(ΔS_pair), so a proposal with a link of zero weight
is rejected.

**Derivative of the rod action.** ∂b/∂σ = -b/σ and ∂σ/∂τ = 2λ, so
∂_τ ln(1 - e⁻ᵇ) = -2λ (b/σ)/expm1(b). A link of zero weight is never sampled, and its
derivative is returned as 0.

**Two rods and the Bose-Fermi mapping.** For two rods 1 - e⁻ᵇ is the ratio of the
determinant ρ₀(x₁, y₁)ρ₀(x₂, y₂) - ρ₀(x₁, y₂)ρ₀(x₂, y₁) of single-particle links (λ each) to
its diagonal term in the shifted coordinates x₁ - a, x₂ (ordered x₁ > x₂), whose exponents
differ by 2(x₁ - a - x₂)(y₁ - a - y₂)/(4λτ) = b: two hard rods are two free fermions in the
distance between the faces at every τ. For N > 2 the pair product Π(1 - e^{-b_ij}) is not
the N × N determinant (Karlin-McGregor), so the gas carries a pair-product error when three
rods meet within √σ; for rods the factor of two non-neighbours, which the neighbours keep
apart by more than a, is not that of hard points either.

**Tonks mapping on a ring.** In the coordinates yᵢ = xᵢ - (i - 1)a of the ordered rods
x₁ < … < x_N < x₁ + L, the hard-rod constraints become y₁ < … < y_N < y₁ + L′, L′ = L - N a,
and the kinetic energy is unchanged: hard points on L′. The ring adds a twist. Taking x₁
round the ring relabels the rods cyclically, (x₂, …, x_N, x₁ + L), which in y is the cyclic
relabelling on L′ followed by a shift of every yᵢ by a. A Slater determinant of plane waves
e^{ikⱼy} picks up e^{iKa}, K = Σkⱼ, from the shift and (-1)^(N-1) from the cyclic
relabelling, so the bosonic periodicity requires

    e^{ikⱼL′} = (-1)^(N-1) e^{-iKa}:   kⱼ L′ = 2π Iⱼ - K a,

with distinct Iⱼ, integer for odd N and half-integer for even N. Summing over j gives
K L′ = 2π ΣIⱼ - N K a, so K = 2π ΣIⱼ/L, and E = λ Σkⱼ². At a = 0 these are free fermions on
L; for a > 0 the energy is not that of hard points on L′, which leave out the twist: for four
rods of length 1 on a ring of 10 at β = 1, λ = 1/2 the exact energy is 3.9080 and that of
four hard points on 6 is 3.8274. For two rods the centre of mass and relative coordinate give
the same spectrum independently: Ψ = e^{iKX} sin(q(x - a)), q(L - 2a) = πj, K = 2πn/L with n of
the parity of j + 1, E = λ(K²/2 + 2q²).

**Box.** The relative coordinate of two rods moves on a ring of length L - 2a between the two
faces of the core. The reading of a pair link (§1) keeps the face nearer to the link and leaves
out the far one, whose image term is ρ₀ of a path reflected there: relative to the free link,
exp(-(L - a - |x|)(L - a - |x′|)/σ), at most exp(-(L - 2a)²/(4σ)) at the antipode. `System`
applies the bound of every pair propagator to this free length, L - 2a ≥ 8√σ, where the term
is below e⁻¹⁶; at a = 0 the bound is the one on L. The images of the two particles' own links
do not depend on a and stay below exp(-L²/(8σ)).

**Derivative of the contact action.** With P = 1 - Q, ∂w/∂σ = w/(2σ), ∂u/∂σ = -u/(2σ),
∂z/∂σ = (w - u)/(2σ), ∂E/∂σ = E a/σ, and q = √π erfcx(z), h = 1 - z q, with q′ = -2h and
h′ = 2z h - q,

    ∂P/∂σ = (w/(2σ)) (h′ - 4u h),   ∂(ρ/ρ₀)/∂σ = E (∂P/∂σ - Q a/σ),
    ∂_τ u = 2λ ∂(ρ/ρ₀)/∂σ / (ρ/ρ₀).

**Conditioning.** For a crossing link at strong coupling ρ/ρ₀ = P = h + u q, where
h ≈ 1/(2z²) and P ≈ u/z: forming 1 - Q directly loses 2z² ulp. The code forms
ρ/ρ₀ = (1 - E) + E (h + u q) with 1 - E = -expm1(-a), both terms non-negative, and log1p(-E Q)
when E Q < 1/2. h and h′ themselves are differences of nearly equal terms at large z; for
z ≥ 8 they come from the asymptotic series h = Σₙ (-1)ⁿ⁺¹ (2n - 1)!!/(2z²)ⁿ (20 terms, exact
to rounding there, against 512-bit arithmetic) and q = (1 - h)/z. Below 8 the closed form
loses up to 1.5·10⁻¹³ of h and 10⁻¹¹ of h′ (9.6·10⁻¹² at z = 7.97). There q = √π erfcx(z)
is the Chebyshev series of 43 terms in t = (z - 4)/4 on [0, 8], computed in 256-bit
arithmetic and accurate to 1.1·10⁻¹⁵ relative (at z = 7.97),
so that the sampling loop depends on Base alone. The action and its derivative are then
correct to 10⁻¹² and 10⁻¹⁰ relative from z = 0.5 to 100 and up to g = 10¹², where 1 - E Q is
10⁻¹¹.

**Periodic box.** The relative link is that of §1: displacement D = Δ₁ - Δ₂, the
difference of the two particles' minimum-image links, from the end nearer to contact at its
minimum image. In one dimension contact is then the image nearest the midpoint of the link,
the one the link most likely touches, and the reading is continuous: where |x| = |x′| the two
choices are the same link reflected and reversed. Read from the minimum images of the
separation on the two slices instead, two particles that move apart past the antipode would
be read through contact, which a hard core forbids: on a ring of L = 1, A going 0.1 → 0.4
and B going 0 → -0.3 have separations 0.1 and -0.3, but their relative link runs from 0.1
to 0.7 and never touches contact. The left-out terms weigh below exp(-L²/(8σ)) per link
(§1). For two hard-core bosons at β = 1, M = 4, σ = 0.25, the transfer matrix of π on the
torus of (x₁, x₂) lies below the exact energy by 0.49 at L = 4√σ, 0.019 at 6√σ, 1.4·10⁻⁴ at
8√σ and 2·10⁻⁶ at 9√σ. Hence `System` requires L ≥ 8√σ of every pair propagator: there the
bias is below the statistical error of a long run, and below it the bias grows by two orders
of magnitude per 2√σ. Read from the separations on each slice, the sampled energy at 8√σ is
0.029 low.

**Dimension.** The left-out weight per link and coordinate, exp(-L²/(8σ)), does not depend on
the dimension; what it changes does. Two images of a relative link compete only when one
particle moves about L/2 in one time step. In one dimension the two images then pass on
opposite sides of contact, so for a hard core one of them has zero weight and the other
does not. In d ≥ 2 the two images differ in their pair factor only where one of them passes
within reach of contact, about √σ for the scattering correction of `ContactInteraction`
and never beyond its range R < L/2. That costs a further factor of order (√σ/L)^(d-1) and
the strength of the coupling, against a prefactor exp(-L²/(8σ)) that falls by two orders
of magnitude per 2√σ near 8√σ. The bias in d ≥ 2 is therefore expected below the
one-dimensional one at the same L/√σ, and the box that reaches the same accuracy smaller by
about √σ.

The measurement takes two bosons of `ContactInteraction(3)` (a/√σ = 0.25) at β = 1, M = 4,
σ = 0.25, with rmax = 1.9√σ. The reference keeps every image of the two links,
Σ_{n,m} ρ₀(Δ_p + nL) ρ₀(Δ_q + mL) R(r → r + D + (n - m)L), with the pair factor of a link
taken against the one image of contact that holds both of its ends within the range, and 1
where none does (for R < L/2 that is the propagator itself, not an approximation to it).
The two energies come from 10⁷ independent samples of free closed paths of two bosons
(windings and exchange drawn exactly), reweighted to the sampled weight and to the reference,
with a jackknife error over 200 blocks. ADR 0034 records the result: the sampled energy lies
above the reference by 4·10⁻⁶ of itself at 8√σ (1.2·10⁻⁵ with a range up to the antipode),
1.7·10⁻³ at 6√σ, 2.5 % at 5√σ and 47 % at 4√σ, from 6√σ on 6 to 20 times less than the
one-dimensional hard core, so that two dimensions would reach the accuracy of one at about
7√σ. One √σ does not justify a second bound, so the bound of the periodic box above holds in
every dimension. Three-dimensional pair propagators (§19, §20) keep it, measured with a core
in two and three dimensions in §20.

**Start.** Free closed paths of neighbours in a degenerate hard-core gas cross with
certainty, and a redraw never succeeds. When the pair action gives a crossing link zero
weight in one dimension, the worldlines start straight, each at one point, in order at
spacing 2 initial_extent/N, which has positive weight at any density of point particles and
for rods whenever the spacing exceeds a. Every start, ordered or drawn, passes the same check
for links of zero weight, so rods that do not fit (N a ≥ L with the default extent of the
whole box) throw an `ArgumentError` at construction.

**Validated by** `test/system/lieb_liniger.jl` (the pair action against the eigenstate sum
with walls to 10⁻¹² and against 512-bit arithmetic up to g = 10¹², the derivative, u ≤ 0, the
link geometry past the antipode, and the box bound), `test/system/hard_rods.jl` (the rod
action against the eigenstate sum with a wall, the limit g → ∞, the free-length bound and
ordered starts of dense gases), `test/scenarios/lieb_liniger_pair.jl` and
`test/scenarios/lieb_liniger_ring.jl` (two bosons against exact finite-M references, four
hard-core bosons against the Bose-Fermi mapping) and `test/scenarios/hard_rods_ring.jl` (two
rods exact at every M, four against the twisted mapping). Those files state the pair-product
error of their many-body comparisons.

## 19. Inverse-square pair propagator (`InverseSquareInteraction`)

**Partial waves.** Two particles with kinetic scale λ interacting by V(r) = g/r², g > 0,
have the relative Hamiltonian H = -D∇² + g/r², D = 2λ, in d = 1, 2 or 3 dimensions. With
μ = (d - 2)/2 and R(r) = r^{-(d-1)/2} φ(r) the radial equation of partial wave ℓ reads
-D[φ″ - ((ℓ + μ)² - 1/4 + γ)/r² φ] = Eφ, γ = g/D = g/(2λ): the inverse-square potential adds
to the centrifugal term, so wave ℓ is the free radial problem with the Bessel order ℓ + μ
raised to νℓ = √((ℓ + μ)² + γ). For γ > 0 the propagator is built from the solution regular
at contact, I_ν with ν > 0: the Friedrichs extension, the limit of the potential cut off at
small r, which the Feynman-Kac weight of a repulsive potential describes. The free relative propagator, σ = Dτ = 2λτ, expands with the Gegenbauer addition theorem,
z = |r||r′|/(2σ), c = r̂·r̂′:

    ρ₀(r, r′) = (4πσ)^{-d/2} e^{-(r² + r′²)/(4σ)} e^{zc},
    e^{zc} = Γ(μ)(z/2)^{-μ} Σ_ℓ (ℓ + μ) C_ℓ^μ(c) I_{ℓ+μ}(z),

and ρ is the same sum with I_{ℓ+μ} replaced by I_{νℓ}. The ratio is a function of z and c
alone:

    ρ/ρ₀ = Γ(μ)(z/2)^{-μ} e^{-zc} Σ_ℓ (ℓ + μ) C_ℓ^μ(c) I_{νℓ}(z).

In two dimensions (μ → 0) this is e^{-zc}[I_{ν₀} + 2Σ_{m≥1} T_m(c) I_{νm}], in three
√(π/(2z)) e^{-zc} Σ_ℓ (2ℓ + 1) P_ℓ(c) I_{νℓ}. In one dimension (μ = -1/2) the two waves are
even and odd, e^{zc} = √(πz/2)(I_{-1/2} + c I_{1/2}) with c = sign(x x′), and both get the
order ν = √(1/4 + γ): ρ/ρ₀ = √(πz/2) I_ν(z) e^{-z}(1 + c), which is √(2πz) e^{-z} I_ν(z) on
one side of contact and 0 across it. The particles cannot cross for any g > 0. At γ → 0 it
is 1 - e^{-2z} = 1 - exp(-|x||x′|/σ), the hard core of §18, and not the free propagator: the
even wave jumps from order -1/2 to 1/2. With g = 2λ α(α - 1) this is the Calogero model,
ν = α - 1/2. These are the known propagators of the inverse-square potential (e.g. Khandekar
and Lawande, Phys. Rep. 137, 115 (1986)) in the package's units.

Written with Ĩ_ν = e⁻ᶻ I_ν, every term carries e^{z(1 - c)}, and ρ/ρ₀ depends on the link
through z = √(rr rr′)/(2σ) and z(1 - c) = (dd - (|r| - |r′|)²)/(4σ), both read from the squared
lengths. The repulsion holds 0 ≤ ρ/ρ₀ ≤ 1 (Feynman-Kac, V ≥ 0), and the propagator vanishes
at contact as z^{ν₀ - μ}, so the pair action is `-Inf` there in every dimension.

**Derivative.** With c fixed and z ∝ 1/τ, ∂_τ u = -(z/τ) ∂_z(ρ/ρ₀)/(ρ/ρ₀), and from
I′_ν = I_{ν+1} + (ν/z) I_ν, ∂_z[(z/2)^{-μ} e^{z(1 - c)} Ĩ_ν] = (z/2)^{-μ} e^{z(1 - c)}
[Ĩ_{ν+1} + ((ν - μ)/z - c) Ĩ_ν], term by term.

**Virial.** Under a uniform spatial scaling of both relative-link endpoints by a, c is fixed
and z scales as a². Thus ∂_{ln a}u = 2z∂_z u = -2τ∂_τu. In the virial estimator the exact
pair-link contribution is -∂_τu - (∂_{ln a}u)/(2τ), so it vanishes. This agrees with the
homogeneous-potential virial U + r·∇U/2 = 0 for U = g/r². `pair_action_virial` of the
propagator is therefore zero, and `VirialEnergy` keeps the external-potential term and the
usual periodic-image correction for the free links.

**Summation.** No closed form exists in two and three dimensions: the orders νℓ are not
equally spaced, so neither a recurrence in ℓ nor a generating function sums them. The sum is
evaluated directly. |C_ℓ^μ(c)| ≤ C_ℓ^μ(1) for μ ≥ 0, so wℓ Ĩ_{νℓ} bounds each term (wℓ the
degeneracy weight), and Ĩ_ν ≈ e^{-ν²/(2z)}/√(2πz) for ν² ≪ z² falls faster than wℓ grows once
ℓ + μ > √z. The sum stops at the first term past that point whose bound is at most 10⁻¹⁷ of
the summed bounds, about 9√z terms for large z. At a fixed z, Ĩ_ν(z) underflows to zero at a
finite ν, so the sum also ends where the bounds are subnormal and 10⁻¹⁷ of their sum rounds
to zero, as for a strong coupling near contact (γ = 10⁴ and z = 0.05, where
Ĩ_{ν₀} = 6·10⁻³¹⁹); where every bound is zero the ratio is zero, a link of zero weight. At
z = 245 a pair link costs 12 μs, at z ≈ 10 about 3 μs, against 0.1 μs in one dimension.

**Accuracy.** For c < 0 the terms alternate and their sum cancels: the summed bounds are
e^{z(1 - c)} times the result's scale, so ρ/ρ₀ carries an absolute error of about
ε e^{z(1 - c)}, ε the relative accuracy of the terms. Since dd ≥ 2(|r||r′| - r·r′),
z(1 - c) ≤ dd/(4σ), and the error of ρ = ρ₀ (ρ/ρ₀) is at most ε (4πσ)^{-d/2}
e^{-(|r| - |r′|)²/(4σ)}: about 10⁻¹⁵ of the free peak on any link. Where the rounding exceeds
the true ratio, the evaluated one may fall to zero or below, and the link gets zero weight
(its true weight is below that error); a ratio rounded above 1 is set to 1, and its
τ-derivative to 0, the derivative of the action as evaluated. The same
deterministic function serves every move in both directions, so detailed balance holds
exactly for the evaluated weight. A link through contact between separations of 9.5√σ and
8.9√σ on opposite sides (z = 42, c = -1) is such a link; its free weight is e⁻⁸⁴ of the peak.

**Modified Bessel function.** Ĩ_ν(z) for ν ≥ 0, z > 0 is computed from Base alone, in four
regions chosen against the power series in 512-bit arithmetic:

- ν ≥ 15: Debye's uniform expansion, Ĩ_ν(z) = exp(ν²/(s + z) + ν ln(z/(ν + s)))
  Σ_{k≤15} u_k(p)/ν^k /√(2πs), s = √(ν² + z²), p = ν/s, with the polynomials u_k from their
  recurrence in rational arithmetic; the first omitted term, max_p |u₁₆|/15¹⁶ = 7·10⁻¹⁶, and
  less beyond;
- ν < 15, z > 40: Hankel's expansion Σ_k (-1)^k a_k(ν) z^{-k}/√(2πz), summed past its largest
  term (at most e^{ν²/(2z)} < 17 times the result) until the terms fall below 10⁻¹⁷;
- ν < 15, z < 10⁻⁴: the first two terms of the power series,
  (z/2)^ν e⁻ᶻ [1 + (z/2)²/(ν + 1)]/Γ(1 + ν), whose omitted terms are below 2·10⁻¹⁸ of the sum.
  There the values of Miller's recurrence grow by 2(k + m)/z per order: it loses accuracy
  (6·10⁻¹⁴ relative at z = 10⁻¹²) and overflows near z = 10⁻⁶⁰;
- ν < 15, 10⁻⁴ ≤ z ≤ 40: Miller's backward recurrence over the orders k + m, m = ν - ⌊ν⌋, from
  k = ⌊ν⌋ + ⌈z⌉ + 20, normalised by the Gegenbauer expansion of eᶻ at c = 1,
  Σ_k b_k I_{k+m}(z) = eᶻ (z/2)^m/Γ(1 + m), b₀ = 1, b_k = 2(k + m) Γ(k + 2m)/(k! Γ(1 + 2m)),
  whose terms are all positive. 1/Γ(1 + m) on [0, 1] is a Chebyshev series of 17 terms.

Measured over 0 ≤ ν ≤ 1000 and z from the smallest subnormal number to 1000, every value is
within 5·10⁻¹⁵ of the scale 1/√(2πz) of Ĩ₀, which is the error that enters the propagator.
Below ν = 15 the relative error is within 10⁻¹⁴. From ν = 15 on, the exponent of the Debye
expansion, up to about 700 in magnitude near underflow, carries a rounding error of a few
10⁻¹⁶ of itself: the relative error is within 4·10⁻¹⁴ down to e⁻⁵⁰/√(2πz) and within
2.5·10⁻¹³ down to underflow.

The squared pair table (§20) also needs the slope z d/dz[√z Ĩ_ν]/√z = (1/2 + ν - z) Ĩ_ν +
z Ĩ_{ν+1}, from the same four regions (`scaled_besseli_slope`). The recurrence form cancels to
(ν² + 1/4)/(2z) of its terms at large z, so the slope is the term-by-term derivative where an
expansion applies: Σ_k (-1)^k (-k) a_k(ν) z^{-k}/√(2πz) for Hankel's, and for Debye's, since
z d/dz of its exponent is ν²/(s + z), z d/dz ln √(z/s) = p²/2 and z dp/dz = -p (z/s)²,
Ĩ_ν (p²/2 + ν²/(s + z)) - (z/s)² P Σ_k p d/dp[u_k(p)]/ν^k with P the prefactor
exp(ν²/(s + z) + ν ln(z/(ν + s)))/√(2πs). In the power series
and Miller's region, z ≤ 40, the recurrence form loses at most a factor of order 40, with
Ĩ_{ν+1} = Ĩ_ν f_{n+1}/f_n from the recurrence. Measured against the power series in 512-bit
arithmetic for 0 ≤ ν ≤ 70 and 10⁻⁴ ≤ z ≤ 10⁴, the slope is within 10⁻¹⁴ of 1/√(2πz).

**Periodic box.** The pair link is read against the nearest image of contact (§1, §18), and
the other images of contact are left out. For a contact interaction those carry a weight
below exp(-L²/(8σ)); for g/r² they also carry the tail g/|r - nL|², which is not small. The
sampled interaction is therefore g/r² of the minimum-image separation, not its periodic sum
(in one dimension the sum is the Sutherland potential g(π/L)²/sin²(πx/L)). The tests use a
trap, where the box does not enter, so the reading of a link past the antipode in two and
three dimensions has no exact test with this interaction (ADR 0059).

**Exact finite-M reference.** In a harmonic trap V = r²/2 at λ = 1/2 the weight of two
particles factorises into a centre-of-mass ring polymer and a relative chain with kernel
e^{-τr²/8} ρ(r, r′) e^{-τr′²/8} (§11). In wave ℓ its radial part is a Gaussian times
I_{νℓ}(rr′/(2τ)), and such kernels compose by Weber's integral
∫₀^∞ e^{-pt²} I_ν(at) I_ν(bt) t dt = e^{(a² + b²)/(4p)} I_ν(ab/(2p))/(2p) exactly as the
Gaussian kernels of one dimension do. The eigenvalues are t^{2n + νℓ + 1}, t = e^{-η},
cosh η = 1 + τ²/2, those of the one-dimensional primitive oscillator, t^{n + 1/2}, at the
orders ±1/2 (its even and odd states), and the prefactor, independent of ν, is 1 (Mehler's
formula). Hence Zℓ = t^{M(νℓ + 1)}/(1 - t^{2M}), the identity weighs Σ deg Zℓ, the exchange
Σ (-1)^ℓ deg Zℓ, and the energy is -∂ ln Z/∂β at fixed M. The only time-step error left is
the trap's, and it is part of the reference. In one dimension N Calogero particles in the trap
have E = ω(N/2 + α N(N - 1)/2 + Σⱼ j nⱼ) (the excitations of N free bosons with quanta jω,
j = 1..N); for N > 2 the pair product is not exact at finite τ.

**Validated by** `test/system/inverse_square.jl` (Ĩ_ν against the 512-bit power series across
every region boundary and at the extremes of z and ν; the partial waves ℓ ≤ 2 of the pair
action against the eigenvalues t^{2n + νℓ + 1} to 10⁻¹⁰ in one to three dimensions; the sum
against 512-bit arithmetic on links of every direction, where the ratio is at most 0.996
wherever the tolerance is below 1, so the clamp to 1 hides no excess; the sign and
monotonicity of the action, the crossing link, the Calogero closed form at α = 2, the
hard-core limit, subnormal waves at γ = 10⁴, and the derivative) and
`test/scenarios/inverse_square_pair.jl` (two trapped particles in one to three dimensions
against the exact finite-M energy and exchange, the 2D virial energy against the same exact
finite-M reference, three Calogero particles against the continuum).

## 20. Squared pair propagator of an isotropic pair potential (`PairPotentialInteraction`)

**Pair action.** Two particles with kinetic scale λ and pair potential V(r) have the relative
Hamiltonian H = -D∇² + V(r), D = 2λ, in d dimensions. With σ = Dτ the free relative
propagator is ρ₀(r, r′) = (4πσ)^(-d/2) exp(-|r - r′|²/(4σ)), and the pair-product action
of a link is u = ln(ρ/ρ₀) with ρ = ⟨r|e^{-τH}|r′⟩ (Ceperley 1995). The weight of a path is
the product over slices of the free single-particle links, the external potential, and
exp(Σ_{pairs} u) over the relative links; u is a fixed function of the link, so every move
keeps the acceptance it has for any pair action, with the pair factor exp(Σ Δu) of the
changed links in the ratio of new to old weights, and a link with u = -Inf rejected. The
energy estimators read ∂u/∂τ (§8). ρ is computed by matrix squaring (Storer 1968; Klemm and
Storer 1973): ρ(2τ) = ∫ dc ρ(τ; r, c) ρ(τ; c, r′), started from the primitive approximation
at τ₀ = τ/2^K and squared K = `nsquare` times. The primitive error of ρ is O(τ₀²) relative
per link and the composition halves the number of links per squaring, so the error of the
result falls by 4 per squaring (measured below).

**Partial waves.** For d = 2, 3 the propagator of a central potential separates,

    ρ(r, r′) = (r r′)^(-(d-1)/2) Σₙ wₙ(θ) ρₙ(r, r′),   wₙ = (2 - δₙ₀) cos(nθ)/(2π) (d = 2),
    wₙ = (2n + 1) Pₙ(cos θ)/(4π) (d = 3),

with θ the angle between r and r′. Each radial propagator ρₙ squares on its own on
r ∈ (a, ∞), a the core radius (0 without one), with the measure dc: the c^(d-1) of the
volume element cancels against the prefactor (c c)^(-(d-1)/2). The free radial propagator is ρₙ⁰ = (√(r r′)/(2σ)) e^{-(r² + r′²)/(4σ)} I_ν(z),
z = r r′/(2σ), ν = n + (d - 2)/2. The code stores R = ρₙ e^{(r - r′)²/(4σ)}, which for the
free channel is φ(z)/√(4πσ) with φ = √(2πz) e^{-z} I_ν(z) of order 1. In these scaled units
the squaring is

    R′(r, r′) = Σ_c w_c R(r, c) R(c, r′) exp(-(c - m̄)²/(2σ)),   m̄ = (r + r′)/2,

since (r - c)² + (c - r′)² = (r - r′)²/2 + 2(c - m̄)², and its derivative D = σ ∂R/∂σ follows
from the product rule with ∂/∂σ of the Gaussian, D′ = Σ w G [D R + R D + R R (c - m̄)²/(2σ)]
(the new time is 2σ, and σ′ ∂/∂σ′ = σ ∂/∂σ). φ = √(2πz) Ĩ_ν and z φ′ come from the
Bessel function of §19 and its slope, both to 10⁻¹⁴ of φ's scale 1. Channels are kept while φ_ν(zmax) ≥ 10⁻¹⁷ φ_{ν₀}(zmax),
zmax = rmax²/(2σ): 70 channels for helium at τ = 0.025 K⁻¹ and rmax = 6 Å.

In one dimension the relative coordinate is squared on the line [-X, X] without a core, and
on the half-line [a, ∞) with one, since a hard core forbids crossing; the table holds the
link on one side and the link across contact. Without a core, contact is a grid point of the
line and is read directly: a link from contact lies on both sides, so its two entries are
one. Even and odd channels were not used: a
crossing link is their difference, which cancels to e⁻ᵗ of the terms (next paragraph) with
no angle cutoff to rescue it.

**Start.** At σ₀ = σ/2^K each channel starts as its free radial propagator, exact, times
B(r) B(r′) with B = exp(-τ₀V/2), and for a hard core times the image factor of a flat wall,
W = 1 - exp(-(r - a)(r′ - a)/σ₀). W is the exact ratio for a flat wall at a, so the start
puts the node of ρ at r = a and errs only through the curvature of the core, which the
squarings resolve. Near the core the squared propagator then has the node of the hard-sphere
propagator, which the primitive start alone (zero inside, free outside) reaches only as
√τ₀.

**Cutoff.** The start reads V on its grid and cuts it off at rmax: V(r) for a < r < rmax,
V(rmax)/2 on the grid point at rmax, and 0 beyond. The table is therefore the pair action of
V cut off at rmax, whose τ → 0 limit is the primitive action of the cut V, and a tail
correction for V beyond rmax is defined against it. At the jump of the cut V the trapezoidal
sums of the squaring take the mean of the two sides. With V(rmax) whole on that point their
error is first order in the step: the helium table (rmax = 3.5 Å, τ = 0.025 K⁻¹, defaults)
then errs by 9·10⁻⁴ in u at r = r′ = 3.45 Å, against 4·10⁻⁶ with the mean, both measured
against a table of ngrid 301, nangle 48, K = 12. Squaring the full V instead, out to the edge
of the domain, gives u = 0.159 there against 0.109 for the cut V: inside rmax the paths see
part of the tail, which a tail correction would count twice.

**Origin and contact.** V is not read at the core radius, where the wall factor vanishes,
nor at the origin in two and three dimensions, where the free radial propagator does
(φ_ν(0) = 0). A potential that diverges at the origin therefore needs no declared core
there. On the line, contact is a grid point and V(0) is read; V(0) = Inf gives B = 0 there,
and σ₀ ∂B/∂σ₀ = -(τ₀V/2)B is taken as 0 with it. Contact is then impenetrable in the
continuum, but the primitive start lets a link jump between grid points on the two sides.
For g/x² that weight falls by 2^(-ν) per squaring, ν = √(1/4 + g/(2λ)): crossing links read
u ≈ -10 at g/(2λ) = 2 and K = 10, and a steeper divergence leaks less. NaN at contact,
which states nothing about the limit there, and -Inf, whose start weight is unbounded, are
refused.

**Grids.** The table radii rₖ = a + (k - 1)h_T, h_T = (rmax - a)/(ngrid - 1), extend
MARGIN·√σ = 7√σ beyond rmax, where the cut domain changes the table by e⁻⁴⁹. Stage k
(time σₖ = σ/2^(K-k)) uses the table grid refined by the power of 2 that brings its step to
at most 0.5√σₖ, where the trapezoidal sum of a free Gaussian is exact to e^{-2π²/0.25};
the refinements nest, so each squaring keeps every m-th point. Matrices are banded to
|r - r′| ≤ 12√σₖ, beyond which the free factor is e⁻³⁶. The intermediate point is summed by
the trapezoidal rule. It is spectral where the integrand continues evenly beyond the lower
end: on the line (the ends lie beyond every band); at a flat wall where V is flat, since
the image solution ρ₀W is odd in c - a (W itself is not: W(-x) = -eˣW(x)), so a product
of two is even; and at the origin in three dimensions for a V even in r (φ_ν ∝ z^{ν+1/2},
odd powers of c in R, even in R R). A curved core in two and three dimensions, where the
centrifugal term has a slope at a, and a V with V′(0) ≠ 0 at the origin keep that evenness
to a finite order only, and the error is algebraic. At the grid points of the table it
falls by 6 to 7 per halving of the step: 2.7·10⁻⁶, 4.7·10⁻⁷ and 6.5·10⁻⁸ at h = 0.1, 0.05
and 0.025 for hard spheres (a = 0.5, τ = 0.1), the same rate for hard disks and for
e^{-r/0.3} in three dimensions, against rounding at every step for a Gaussian V. That stays
below the interpolation error of the table. In two dimensions without a core R R is odd in
c at the origin (z^{ν+1/2} with integer ν), so the first eight weights take the
Euler-Maclaurin end correction exact for odd polynomials to degree 15.

**Table.** The ratio F = ρ/ρ₀ at a link of radii r, r′ and η = sin(θ/2) is

    F = 1 + eᵗ (4πσ)^(d/2) (r r′)^(-(d-1)/2) Σₙ wₙ(θ) (Rₙ - Rₙ⁰),   t = r r′ η²/σ,

since ρ₀ = (4πσ)^(-d/2) e^{-(r - r′)²/(4σ)} e^{-t}. Differences to the free channel keep the
sum small where V does not reach, but at large t the sum cancels to e⁻ᵗ of its terms, so
rounding grows as eᵗ·10⁻¹⁶ (10⁻⁵ at t = 20 on the harmonic pair). Entries with
t > 20 continue the two preceding angular entries linearly in t with a slope of at most 1,
the slope at which ρ stops falling with the angle; such links have free weight e⁻²⁰ against the
shortest one between the same radii. The table stores v = ln(F/W) with W = 1 -
exp(-(r - a)(r′ - a)/σ) for a core (1 without), smooth at the core where F and W both
vanish, and its τ-derivative ∂v/∂τ = (2λ/σ)(σ∂F/∂σ / F - σ ∂ ln W/∂σ). Entries with
F/W < e⁻²⁵ hold -25 and a zero derivative. Deep overlaps of a soft core then lie on a flat
plateau of weight e⁻²⁵ per link, above their true weight: a chain started there leaves it
by diffusion, and averages are unaffected, since the plateau weighs at most e⁻²⁵ of a free
link. The first radius (the core, or the origin in two and three dimensions, where the
partial waves divide by r) is extrapolated cubically from the next four, and is the floor
where one of them is: a cubic through the floor and the rise of a steep core that the grid
does not resolve overshoots (to +124 for a Lennard-Jones table of step 0.25). For 18 < t < 20,
the action blends into its linear continuation with the quintic smoothstep w = 6x⁵ - 15x⁴ +
10x³, x = (t - 18)/2. Since t ∝ 1/τ, its τ-derivative includes -(v_cont - v_sum)t(2λ/σ) dw/dt.
The zero slope of w at both ends keeps the action and its τ-derivative continuous as an angle
node crosses the cutoff. Away from the blend, the derivative table is the τ-derivative of the
action table to the accuracy of the squaring.

**Lookup.** A link reads u at r = |r|, r′ = |r′| and η² = (|r - r′|² - (r - r′)²)/(4r r′)
from the squared distances: tricubic Lagrange interpolation on (η, r, r′), plus ln W for a
core. In one dimension η selects the side node or the crossing node exactly. An end inside
the core gives -Inf; in one dimension with a core a crossing link gives -Inf at any length,
so the range is Inf there and pairs are not pruned (as for `HardRodInteraction`, §18). The
potential still ends at rmax, which `System` requires below L/2 in every dimension, and on
the line the core of radius a takes 2a from the ring of the relative coordinate, so the box
needs the free-length bound of rods of length a (§18). A link with an end beyond rmax is
otherwise free, so rmax is the range of the interaction (ADR 0004). That differs from the pair
action of the cut V, which the table holds, by the paths of such a link that reach inside
rmax: at most about τ|V(rmax)| next to rmax, falling over √σ beyond it (helium at
rmax = 3.5 Å and τ = 0.025 K⁻¹: 0.088 at r = r′ = 3.52 Å and 0.010 at 4 Å, against
τ|V(rmax)| = 0.16). So V must be negligible at rmax; tail corrections are not applied. The
lookup costs 59 ns without allocation for helium (16 angles).

**Accuracy.** Against the Mehler kernel of the harmonic pair κr²/2 (κ = 2, λ = 1/2,
τ = 0.1, rmax = 3.5, ngrid 71, nangle 17, K = 10, links with r, r′ ≤ 2 and t ≤ 20, where the
cut at rmax weighs below e⁻²²): action error 1.6·10⁻⁷, 2.7·10⁻⁶ and 1.9·10⁻⁶ in one, two
and three dimensions, derivative 5·10⁻⁶, 5·10⁻⁴ and 3·10⁻⁴. Against the inverse-square pair
g/r², whose partial waves are free radial propagators of order
ν = √((n + (d - 2)/2)² + g/(2λ)) (g = 2, λ = 1/2, τ = 0.1, rmax = 3.5, ngrid 71, nangle 33,
links with r, r′ in [0.5, 2] and t ≤ 2): action error 4.2·10⁻⁵, 4.8·10⁻⁵ and 4.7·10⁻⁵,
derivative 2.2·10⁻⁴, 6.7·10⁻⁴ and 2.2·10⁻⁴. Closer to the origin u falls as ln r, which the
cubic interpolation from the first radius does not follow, and at larger t u varies faster
with the angle than the grid resolves (1.6·10⁻² at t = 9.5 with 17 angles, 2.8·10⁻³ with 33).
At the nodes the error falls by 4 per squaring, from 3.6·10⁻⁴ at K = 4 to 5.6·10⁻⁹ at
K = 12 in one dimension. Hard rods in one dimension match the image solution
ln(1 - e^{-(r - a)(r′ - a)/σ}) to 10⁻¹², since the wall start is exact there. Hard spheres
(a = 0.5, τ = 0.1) against a table of ngrid 200, nangle 48, K = 12: action error 3.5·10⁻⁴
where the weight exceeds 10⁻³ (1.9·10⁻⁶ of the free peak in ρ) at the defaults, 4.6·10⁻⁵ at
ngrid 150, nangle 48. Helium (HFDHE2, τ = 0.025 K⁻¹, rmax = 6 Å) against ngrid 300,
nangle 48, K = 12, on links with r, r′ in [1.5, 6] Å and u > -10: maximum error 5.8·10⁻⁴
and rms 9·10⁻⁵ up to t = 10 at the defaults (5.4·10⁻³ and 3·10⁻⁴ at nangle 16). Towards
the angle cutoff the error grows, since u varies fastest with the angle there: 3·10⁻³ up to
t = 15 and 0.16 between 17.5 and 20, which is 1.4·10⁻⁵ of the free weight e⁻ᵗ. Rounding in the cancelling partial-wave sum leaves an absolute error
of ρ/ρ₀ of up to 3·10⁻⁵ near the angle cutoff (measured as the change of the helium table
under a reassociated sum), so u itself is resolved only where ρ/ρ₀ is well above that:
to 7·10⁻⁵ where u > -5 and to 2·10⁻³ where u > -10. The sums run in a fixed order, so the
table is the same on every machine and a seeded chain is reproducible.

**Physical check.** Two hard spheres of radius a = 0.5 in a trap of frequency 1 (λ = 1/2):
the s-wave levels of the relative transfer matrix with the squared action and the primitive
trap action, against the finite-difference levels of -u″ + r²u/4 = E u, u(a) = 0, lie below
by 9.2·10⁻⁴ (ground) and 1.9·10⁻³ (first excited) at τ = 0.1, by 2.3·10⁻⁴ and 4.7·10⁻⁴ at
τ = 0.05 and by 6·10⁻⁵ and 1.2·10⁻⁴ at τ = 0.025, a τ² convergence; the extrapolation of
τ = 0.1 and 0.05 is within 4·10⁻⁶ of the exact levels. Refining the table (ngrid 200,
nangle 64, or K = 13) changes the levels by below 10⁻⁶. Two hard disks of the same radius in
two dimensions, against -u″ + (r²/4 - 1/(4r²))u = E u, lie below by 8.9·10⁻⁴ and 1.9·10⁻³ at
τ = 0.1 and by 2.2·10⁻⁴ and 4.7·10⁻⁴ at τ = 0.05, and the extrapolation is within 3·10⁻⁶.

**Range of a hard core.** For a hard core the range costs more than the grid. A link from
r′ near the core to r beyond rmax keeps about the flat-wall factor
1 - exp(-(r - a)(r′ - a)/σ), which the lookup sets to 1, so rmax = a + c√σ needs c well above
the length of a link. Measured on hard spheres (λ = 1/2, σ = 1) by the excluded volume of a
link, V_ex = ∫d³r ⟨1 - e^u⟩ over free relative links r → r′ (30.7 σ^{3/2} at a = √σ, against
the core volume 4.19), the table at the defaults falls short of a table with
rmax = a + 9√σ, ngrid 301, nangle 64, K = 12 by 0.2 % to 1.1 % of V_ex at c = 4 and by
0.02 % to 0.1 % at c = 5, for a/√σ from 3 down to 0.25. That reference moves by at most
3.4·10⁻⁶ of V_ex at ngrid 451, nangle 96, K = 13 and by 8·10⁻⁸ at rmax = a + 11√σ. At c = 7
the cut is below the grid error, and the defaults (ngrid 100, nangle 32) give
∫d³r ⟨|Δe^u|⟩ = 7.4·10⁻⁵, 4.2·10⁻⁵, 1.7·10⁻⁵, 2.4·10⁻⁶ and 1.7·10⁻⁶ of V_ex at a/√σ = 0.25,
0.5, 1, 2 and 3; ngrid 48, nangle 16 gives 1.1·10⁻³ at 0.25 and 3.5·10⁻⁵ at 3. For two
bosons in the unit trap (β = 1, M = 10, σ = 0.1) the energy at c = 7 and the defaults lies
within 2.4·10⁻⁶ of that reference (at most 1.2·10⁻⁵ of the interaction energy) for a/√σ from
0.25 to 3, and the exchange probability within 10⁻⁶.

**Initial configuration.** Free closed paths of a degenerate gas are wider than the spacing
and overlap a core of comparable size with certainty: 128 hard spheres at na³ = 0.1 and β = 4
(λ = 1/2, M = 40) found no placement in 10⁴ draws per worldline. With a core in two and three
dimensions `System` therefore starts every worldline straight at a uniform random point and
redraws one that has a link of zero weight against those placed before it. Straight
worldlines overlap only where their points lie within the core, so the start places any
density that random sequential addition reaches (tested at na³ = 0.1 for N = 64 and 128).
In one dimension the ordered start of §18 is kept. The start is the initial state of the
chain, not a move, so it enters no acceptance; the moves relax the straight worldlines
during thermalisation.

**Cost.** Construction is dominated by the last squarings of every channel at the table
step: about 0.3 s for the helium workload (ngrid 40, nangle 16, K = 8), 0.5 s for the harmonic
tables of the tests, 1.1 s for helium at the defaults with rmax = 6 Å, on one core. It runs once
per `System` and can be shared by preparing the interaction once
(`PairPotentialPropagator`).

**Box.** Only on the line does the free length L - 2a enter (above), since a core there
forbids crossing at any length and the far face of its image is left out. In two and three
dimensions the range is
rmax < L/2, so a link sees one image of the core, the one its reading holds, and the bound on
L alone suffices whatever the core. Measured as in §18 (two bosons, β = 1, M = 4, σ = 0.25,
free paths on the torus reweighted to the sampled weight and to the weight with every image
of both links, 4·10⁶ samples, ngrid 40, nangle 16, rmax = a + 4√σ or 0.48 L where smaller),
the sampled energy minus the reference, relative to the energy:

| a/√σ | d | L = 6√σ | L = 8√σ | L = 10√σ |
|------|---|---------|---------|----------|
| 0.25 | 3 | (5.0 ± 0.1)·10⁻⁴ | (2.5 ± 0.9)·10⁻⁶ | (1.3 ± 0.6)·10⁻⁸ |
| 1    | 3 | (1.28 ± 0.04)·10⁻³ | (3.5 ± 3.4)·10⁻⁶ | (1 ± 25)·10⁻⁸ |
| 2    | 3 | (8.5 ± 0.6)·10⁻⁴ | (-6.6 ± 4.4)·10⁻⁶ | (2.9 ± 2.4)·10⁻⁸ |
| 3    | 3 |  | (-2.1 ± 3.3)·10⁻⁶ | (-2.7 ± 3.6)·10⁻⁸ |
| 0.25 | 2 | (1.50 ± 0.06)·10⁻³ | (2.2 ± 0.6)·10⁻⁵ | |
| 1    | 2 | (8.6 ± 1.0)·10⁻⁴ | (6.7 ± 10.8)·10⁻⁶ | |
| 2    | 2 | (2.4 ± 1.4)·10⁻⁴ | (-1.9 ± 1.0)·10⁻⁵ | |
| 3    | 2 |  | (1.3 ± 9.7)·10⁻⁶ | (-3.7 ± 5.1)·10⁻⁸ |

At fixed L the bias does not grow with the core, down to L - 2a = 2√σ at a/√σ = 3 and
L = 8√σ, and at L = 2a + 8√σ it is below 10⁻¹² in three dimensions for a/√σ = 2 and 3.

**Validated by** `test/system/pair_potential_propagator.jl` (the harmonic pair against the
Mehler kernel and the inverse-square pair against its Bessel propagator, action and
derivative; a Lennard-Jones potential without a declared core; the cut-off; hard rods against
the image solution; the derivative table; HFDHE2; the s-wave spectrum of two trapped hard
disks and spheres; the box checks; dense hard-sphere starts),
`test/scenarios/pair_potential_pair.jl` (two bosons in a one-dimensional trap, a soft Gaussian
pair and hard rods, each move dominating) and `test/scenarios/pair_potential_pair_3d.jl` (two
hard spheres in a three-dimensional trap), against the exact finite-M transfer matrix of the
relative coordinate with the same table.

## 21. Non-reversible parallel tempering (`Tempering`)

**Target and lifted state.** A tempering ladder of K >= 2 replicas samples the product
distribution

    π(X_1, ..., X_K) = Π_{i=1}^{K} π_i(X_i)

where each replica i has its own inverse temperature β_i (with τ_i = β_i / M at fixed bead
count M), external potential V_i, pair interaction U_i and chemical potential μ_i, on a common
box L, dimension d, kinetic scale λ and stored particle capacity. Following Syed et al.
(J. R. Stat. Soc. B 84, 321 (2022), arXiv:1905.02939), the deterministic even-odd (DEO)
schedule lifts the state to (X, ε) with parity ε ∈ {Even, Odd} and stationary distribution

    π̃(X, ε) = (1/2) π(X).

**Global balance.** One tempering round applies three kernels in sequence:

1. Local exploration L = L_1 ⊗ ... ⊗ L_K, where each L_i runs `swap_every` moves of replica i
   with frozen move sizes (during `measure!`) and leaves π_i invariant, while leaving ε fixed.
   Hence L preserves π̃.
2. Communication C_ε = ⊗_{i ∈ I_ε} S_{i,i+1}, where I_Even = {1, 3, 5, ...} and
   I_Odd = {2, 4, 6, ...} (with i ≤ K - 1). Because the pairs in I_ε are pairwise disjoint,
   the swaps commute and each S_{i,i+1} satisfies detailed balance with respect to
   π_i(X_i) π_{i+1}(X_{i+1}); hence C_ε satisfies detailed balance with respect to π and
   preserves π̃.
3. Deterministic parity flip F: (X, Even) ↦ (X, Odd), (X, Odd) ↦ (X, Even). Because
   π̃(X, Even) = π̃(X, Odd), F preserves π̃.

The composite kernel K = F ∘ C_ε ∘ L therefore satisfies global balance for π̃, and its
marginal on X is π. Because C_Even and C_Odd do not commute, K is non-reversible: an accepted
sequence of swaps carries a configuration ballistically across the ladder in O(K) rounds
instead of the O(K²) diffusive scaling of reversible random-pair parallel tempering.

**Exact swap acceptance ratio.** Proposing to exchange X_a and X_b between adjacent replicas a
and b is symmetric, so the Metropolis acceptance probability is min(1, exp(Δ)) with

    Δ = ln π_a(X_b) + ln π_b(X_a) - ln π_a(X_a) - ln π_b(X_b).

Up to the particle-label factor 1/N! (which cancels because N_a! N_b! = N_b! N_a!), the log
weight of a configuration X = (N, r, P, worm) with gap g (g = 0 in Sector.Z, 1 ≤ g ≤ m̄_k in
Sector.G) and L_X = N M - g present links under replica k is (§1, §12.5, §12.8, §17)

    ln π_k(X) = β_k μ_k N + 1_{g>0} ln C_k(N) - (d/2) L_X ln(4π λ τ_k)
              + Σ_{present links} ln ρ̃_T(r_{p,j}, r_{s(p,j)}; τ_k)
              - τ_k Σ_{present beads} W_k(r_{p,j})
              + Σ_{present pairs, links} u_k(p, q, j)
              - 1_{coupled} (τ_k³ λ / 12) Σ_{j=1}^{M} Σ_{p present} |F_{k,p,j}|².

Here μ_k = 0 in the canonical ensemble, C_k(N) = w_k (4π λ m̄_k τ_k)^{-d/2} / (N M m̄_k) is the
G-sector constant of replica k's `OpenClose` move, ρ̃_T is the image-summed torus propagator
without its (4π λ τ_k)^{-d/2} normalisation (`torus_log_propagator`), W_k is V_k for
`Primitive` and for coupled `TakahashiImada`, or V_k + (τ_k² λ / 12) |∇V_k|² for uncoupled
`TakahashiImada` (`bead_potential`), u_k is the pair action (`pair_action`), and F_{k,p,j} is
the total force on bead (p, j) for coupled `TakahashiImada`.

Substituting ln π_k(X) into Δ gives:

- **Support checks.** If X_b is open (g_b > 0) and replica a has no `OpenClose` or g_b > m̄_a
  (or symmetrically for X_a in replica b), then π_a(X_b) = 0 and Δ = -∞. If any pair link of
  X_b has u_a = -∞ (e.g. a hard-core overlap in replica a), Δ = -∞.
- **Chemical potential.** (β_a μ_a - β_b μ_b)(N_b - N_a).
- **G-sector weight.**
  1_{g_b>0} [ln C_a(N_b) - ln C_b(N_b)] + 1_{g_a>0} [ln C_b(N_a) - ln C_a(N_a)].
  When both configurations are in Z this is zero; when both are in G the N-dependent terms
  cancel and the constant shifts cancel as well, giving zero; when one is in Z and the other
  in G, the ratio C_a / C_b accounts for any difference in tuned sector weight w_k, largest
  gap m̄_k, or time step τ_k. On an accepted swap, each open worm's recorded `limit` is set to
  the receiving replica's m̄_k.
- **Free propagator normalisation.** -(d/2)(L_b - L_a) ln(τ_a / τ_b), which vanishes whenever
  τ_a = τ_b or L_a = L_b (such as canonical Z-sector swaps) and is exact when both β and the
  link count differ.
- **Action fast path.** When β_a = β_b, V_a = V_b and U_a = U_b (for example a μ-only
  grand-canonical ladder), every configuration-dependent action term cancels identically:
  Δ reduces to the chemical potential and G-sector terms in O(1) time, and on acceptance the
  potential, pair-action, worldline-bound and force caches swap directly without recomputation.
  Otherwise only the caches whose parameters differ are recomputed on acceptance: the potential
  cache swaps in place whenever τ_a = τ_b and V_a = V_b, the pair-action cache swaps in place
  whenever τ_a = τ_b and U_a = U_b (and otherwise refreshes symmetrically over p < q), and the
  pruning bounds swap in place whenever both replicas prune (since they depend only on r and L).

**Interaction-strength and generalised parameter ladders (Zhao & Todo, arXiv:2602.05500).**
Strong repulsive interactions suppress particle exchanges and winding-number fluctuations,
slowing single-chain sampling even when β and μ are fixed. Following Zhao & Todo (Phys. Rev. E
113, 065304 (2026), arXiv:2602.05500), an interaction-strength (or external-potential-depth)
ladder holds β, M, L and λ fixed across all K replicas while varying the interaction U_k or
external potential V_k. Because τ_a = τ_b = β/M, the free-particle kinetic action K and
propagator normalisation cancel identically between replicas a and b, and the exact swap log
acceptance ratio reduces to

    ln A = -[(U_a(X_b) + U_b(X_a)) - (U_a(X_a) + U_b(X_b))],

where U_k(X) is the full non-kinetic action of replica k:

    U_k(X) = τ Σ_{present beads} W_k(r_{p,j})
             - Σ_{present pairs, links} u_k(p, q, j)
             + 1_{coupled} (τ³ λ / 12) Σ_{j=1}^{M} Σ_{p present} |F_{k,p,j}|².

This holds identically for `Primitive` (W_k = V_k, no force term), uncoupled `TakahashiImada`
(W_k = V_k + (τ² λ / 12) |∇V_k|²), coupled `TakahashiImada` (W_k = V_k plus the total-force
action), and any exact pair-product propagator (u_k = ln(ρ_k / ρ₀)).

To bridge any interaction U (including parameter-free pair potentials such as `AzizPotential`
or strictly positive-coupling propagators such as `ContactInteraction`, `LiebLinigerInteraction`,
`InverseSquareInteraction` and `HardRodInteraction`) from the non-interacting ideal Bose gas
to the target system within one concrete `System` type, `ScaledInteraction(U, α)` multiplies
the pair action (and its τ-derivative, gradient, Hessian and virial) by α ≥ 0, returning 0 at
α = 0 even inside a hard core of U. Along a ladder 0 = α₁ < α₂ < ... < α_K = 1 sharing one
prepared base interaction at fixed τ:

- The α = 0 rung samples the exact ideal Bose gas (u = 0, core radius 0), where permutation
  cycles and winding numbers mix freely.
- The α = 1 rung samples the exact target interaction U.
- For two rungs with α_a, α_b > 0 sharing the same base interaction u₀ at fixed τ, neither
  configuration can have a hard-core overlap in the other, and the cached pair sums already
  hold u_a(X_a) = α_a S_a and u_b(X_b) = α_b S_b. The pair-action swap contribution therefore
  simplifies to

      Δ_pair = (α_a - α_b)(S_b - S_a)
             = (α_a / α_b - 1) u_b(X_b) + (α_b / α_a - 1) u_a(X_a),

  requiring no `pair_action` evaluations per swap proposal.
- When one rung has α = 0 (say α_a = 0, α_b > 0), u_a(X_b) = 0 identically, while u_b(X_a) is
  evaluated by `cross_pair_action_sum(s_b, s_a)` and returns -∞ (rejecting the swap) whenever
  the ideal-gas configuration violates a hard core of U.

**Round-trip count.** Each slot in 1..K carries a walker label in {Up, Down, Unlabelled},
initialised to Up at slot 1 and Unlabelled elsewhere, and swapped alongside the
configurations. After each swap round, an Up label at slot K flips to Down; a Down label at
slot 1 increments `round_trips` and flips back to Up; an Unlabelled walker arriving at slot 1
is labelled Up. Every increment of `round_trips` therefore records a completed 1 -> K -> 1
traversal of the ladder.

**Validated by** `test/system/tempering.jl` (boundary checks, `SerialEx` vs `ThreadedEx`
bit-identity, `check_invariants` across `Primitive`, `TakahashiImada` with coupled and
uncoupled forces, and canonical and grand-canonical ensembles, and exact finite-M stationarity
on grand-canonical μ, canonical β, 1D and 2D harmonic interaction coupling, `ScaledInteraction`
ideal-gas-to-interacting ladders, and external potential depth ladders).

## 22. Luttinger parameter from the zero modes (`luttinger_parameter`)

**Zero-mode form.** At energies far below the Fermi energy a one-dimensional gas on a ring of
length L is a Luttinger liquid with sound velocity v and Luttinger parameter K. Its spectrum
separates into phonons, which do not depend on the particle number N or the winding, and the
zero modes (ħ = 1)

    E(N, m) = (πv/2KL) (N - N₀)² + (2πvK/L) m²,    m ∈ ℤ,

with N₀ fixed by the density of the background and m the quantum number of the current of the
bosons. A boundary twist e^{iθ} shifts m → m + θ/2π, and the grand-canonical weight of N
shifts N₀ to a centre ν that absorbs μ. Summed over the phonons the partition function
factorises into a sum over N and a sum over m. The first is

    P(N) ∝ e^{-a(N - ν)²},    a = πβv/(2KL).

The second is Ξ(θ) ∝ Σ_m e^{-A(m + θ/2π)²} with A = 2πβvK/L, and the Poisson summation
Σ_m e^{-A(m + x)²} = √(π/A) Σ_W e^{-π²W²/A} e^{2πiWx} gives the Fourier series in θ whose
coefficients are the probabilities of the winding number W (the number of times the
worldlines go round the ring):

    P(W) ∝ e^{-bW²},    b = πL/(2Kβv),    A b = π².

N and W are independent in this form, and v cancels in the product:

    K = π/(2√(ab)).

**Validity.** The form needs T ≪ E_F, so that the dispersion is linear, and the cross term between N - ν and m that a curved dispersion adds is dropped. It needs no
condition on the widths of the distributions: a and b of order one or larger are the regime in
which the discreteness matters. When both are small, ⟨δN²⟩ → 1/2a and ⟨W²⟩ → 1/2b, and
π√(⟨W²⟩⟨δN²⟩) → K, the moment form; when either is large it fails, since ⟨δN²⟩ ≈ 2e^{-a} for
integer ν and a ≫ 1. For hard points (the Tonks gas), K = 1 and v = 2πλρ.
The exact distributions of free fermions with the twist θ + π(N - 1) (the boson twist plus the
sign of a cyclic permutation of N fermions), computed in `test/helpers/luttinger.jl`, give for
β = 1.7, L = 3, ⟨N⟩ = 2.9 the fit K = 0.987, 1.3 % below one, and the moment form 0.84. This is
the systematic error of the zero-mode form at that size, not of the estimator.

**Estimator.** Each histogram is conditioned on its range (0..capacity for N, -wmax..wmax for
W), so the likelihood of the probabilities pₙ of the histogram is Σₙ pₙ ln[e^{-a(n-ν)²}/Zₐ,ν] with
Zₐ,ν the sum over that range alone. P(N) is an exponential family with the statistics
(-n², n) and natural parameters (a, 2aν), P(W) with the statistic -W² and the parameter b, so
the log-likelihood is concave and its maximum is where the model's moments equal those of the
histogram. It is found by Newton's method with backtracking on the log-likelihood. The maximum
lies at a = ∞ when N takes at most two values (one for W), and the function
refuses; the canonical ensemble is the case of one value. K is formed from the two fits, and the error
is the delete-one-block jackknife of §16 with block l deleted from both histograms, whose samples are the same and whose blocks therefore
cover the same steps: the error holds the autocorrelation of both and their correlation. As
N and W are independent in the model, its large-sample form is
δK/K = ½ √((δa/a)² + (δb/b)²). The mean is bias-corrected by the jackknife as in §16.

**Validated by** `test/scenarios/luttinger_tonks.jl`: hard points on a ring against the exact
distributions at finite τ, and the moment form that is wrong at the same run.

## 23. Fourth-order action of Chin (`Chin`)

The Takahashi-Imada action of §17 is fourth order for the trace only, because it leaves the
commutator [T, [T, V]] in the effective Hamiltonian and removes it by the cyclic property of the
trace. The factorisation of Chin removes it as an operator, so that one step approximates
exp(-εH) to order ε⁵ as a kernel and not only under the trace. Write C₁ = [T, [T, V]] and
C₂ = [V, [T, V]] = 2λ|∇V|² (§17).

**One step.** With ε = 2τ, the step is

    G = exp(-εP) exp(-εT/2) exp(-εR) exp(-εT/2) exp(-εP),    P = V/6 + ε² g₁ C₂,    R = 2V/3 + ε² g₂ C₂.

*Symmetric composition.* For e^{X/2} e^{Y} e^{X/2} = exp(X + Y + [Y,[Y,X]]/12 - [X,[X,Y]]/24 + O(5)).
The inner factor exp(-εT/2) exp(-εR) exp(-εT/2) has X = -εT, Y = -εR. With the outer step
X = -2εP, Y the logarithm of the inner factor, and a = 1/6, b = 2/3 for the weights of V in P
and R, the terms of third order in ε are

    ε³ [ (b/24 - a/6) C₁ + (b²/12 - ab/6 - a²/6) C₂ ] = ε³ (0 · C₁ + C₂/72)

for a = 1/6, b = 2/3, and the term of first order is -ε(T + V). The weight a = 1/6 is the one
that makes the coefficient of C₁ vanish: the C₁ coefficient is b/24 - a/6 with 2a + b = 1, which
is zero at a = 1/6. Hence

    ln G = -ε (T + V) + (ε³/72) C₂ + O(ε⁵)

(checked numerically against random matrices T and V: the fitted coefficients of ε³ C₁ and
ε³ C₂ are 0 and 1/72 to 10⁻⁵ at ε = 0.01). The gradient terms of P and R add -ε³ (2g₁ + g₂) C₂ to the
exponent, so that

    2 g₁ + g₂ = 1/72    gives    G = exp(-εH) + O(ε⁵).

Only the sum is fixed. The parameter α ∈ [0, 1] splits it as g₁ = α/144 and g₂ = (1 - α)/72,
which keeps both terms non-negative, so that the weight exp(-τ ε² g C₂) of a bead stays bounded.

**Slices.** Consecutive steps share the factor exp(-εP) at their boundary, which merges into
exp(-2εP). With the kinetic links exp(-τT) of size τ = ε/2 the chain has two kinds of slice,
alternating, each carrying exp(-τ U_j) with U_j = c V + d τ²λ|∇V|², the odd slices the merged P and the even slices R:

    odd j:   c = 2/3,  d = 2α/9
    even j:  c = 4/3,  d = 2(1 - α)/9

Explicitly, ε³ C₂ = 16 τ³ λ|∇V|², so that 2ε(V/6 + ε² g₁ C₂)/τ = (2/3) V + 32 g₁ τ²λ|∇V|² and
ε(2V/3 + ε² g₂ C₂)/τ = (4/3) V + 16 g₂ τ²λ|∇V|². With g₁ and g₂ above the gradient weights are
2α/9 and 2(1 - α)/9. The weights of V average to one over a pair of slices, and M must be even
so that the pattern closes on the ring; slice j is odd or even by its bead index, which is also
the parity of every chain position j + i - 1 of a window. The bead count M enters through
the parity and nothing else.

**Weight.** The target distribution of §1 changes in its potential term only: τ Σ V becomes
τ Σ_{j,p} U_j(x_{j,p}). With exact pair propagators (§10, §18) the pair term is part of the
kinetic factor, K = T + U with U commuting with V, so that [V, [K, V]] = [V, [T, V]] and only the
external potential is corrected. With a pair potential U in the primitive approximation
(`HarmonicInteraction`), slice j carries τ [c_j (Σ_p V(x_p) + Σ_{p<q} U(x_p - x_q)) + d_j τ²λ Σ_p |F_p|²]
with the total force F_p = ∇V(x_p) + Σ_{q≠p} ∇U(x_p - x_q) (§17). The pair potential enters each
link j → j + 1 with the alternating end weights -τ/2 (c_j U(r) + c_{j+1} U(r′)), which sums to
-τ Σ_j c_j Σ_{p<q} U(r_{pq,j}) on closed rings, and the squared total force enters each slice
through the force cache (`ForceCache`, ADR 0068) with the slice weight d_j τ³λ.

**Moves.** The acceptance of every canonical move (§4 to §6) and every worm and grand-canonical
move (§12) is that of §1 with ΔV replaced by the change of Σ U_j over the beads that change,
each bead at its own slice, plus the change of -Σ_j d_j τ³λ Σ_p |F_p|² when forces are coupled:
the proposals do not depend on the potential term, and M is even so the parity of any chain
position j + i - 1 equals that of mod1(j + i - 1, M). The potential cache holds U_j at each bead
(or c_j V when forces are coupled).

**Open sector and G-sector estimators.** In the G sector (§12.5, §12.7) a worm with head on slice
j_h and gap g has tail on slice j_t = mod1(j_h + g, M), so its head and tail have the same parity
when g is even and opposite parity when g is odd. Every present bead carries its slice weight
exp(-τ U_j), and with coupled forces every slice j carries exp(-d_j τ³λ Σ_{p present} |F_p|²).
Because M is even, half of the M head slices are odd and half are even, so the open-chain weight
of ℓ = kM - g links averaged over head slice is W_k(g) = ½ (W_k^{odd}(g) + W_k^{even}(g)), and
G_M(x, y; gτ) = ½ (G_M^{odd}(x, y; gτ) + G_M^{even}(x, y; gτ)) remains symmetric under x ↔ y
for every g (time reversal maps odd-to-even chains onto even-to-odd chains). End regrowth (§12.7)
weighs each candidate end by `bead_potential(s, x, k)` on its slice k, the pair action of its
present link, and `-d_k τ³λ Σ_p |F_p|²` when forces are coupled.

**Thermodynamic energy.** E = -∂ ln Z/∂β at fixed M as in §8, with ∂(τ U_j)/∂τ = c_j V + 3 d_j τ²λ|∇V|²:

    E = ⟨ dN/(2τ) - Σ⟨|Δ + nL|²⟩/(4λτ²M) + (1/M) Σ_{j,p} [c_j V + 3 d_j τ²λ G] - (1/M) Σ ∂_τ u ⟩,    G = |∇V|².

With coupled forces the bead term is c_j V, the slice force term is 3 d_j τ²λ Σ_p |F_p|², and
∂_τ u carries the alternating link weights -½ (c_j U(r) + c_{j+1} U(r′)).

**Virial energy.** As in §17 the bead part of r·∇S is τ r·∇U_j, and eliminating the kinetic term
as in §9 gives the bead term c_j V + 3 d_j τ²λ G + (c_j/2) r·∇V + d_j τ²λ r·Hg, with g = ∇V and H
the Hessian of V (∇G = 2Hg). With coupled forces the pair virial on slice j is weighted by c_j
and the force virial adds (τ²λ/M) Σ_j d_j (3 Σ_p |F_p|² + Q_j) with Q_j of §17. Its expectation
equals that of the thermodynamic estimator exactly.

**Harmonic reference.** In the trap V = ω²x²/2 with λ = 1/2 the weight of bead j is harmonic,
U_j = (c_j + d_j (τω)²) ω² x²/2, with a frequency of its own on the odd and the even slices. The ring is a Gaussian
with a two-site cell. With u_j = τ²ω² (c_j + d_j τ²ω²) the modes of the cell angle φ have the
determinant D(φ) = (2 + u₁)(2 + u₂) - 2 - 2 cos φ, where φ = 4πk/M for the closed ring and
(2k + 1) 2π/M for the ring closed onto -x, with k < M/2. Then ln z = -½ Σ_φ ln D, and

    E = (1/2M) Σ_φ [u₁′(2 + u₂) + u₂′(2 + u₁)] / D(φ),    u_j′ = ∂_τ u_j = 2τω² c_j + 4τ³ω⁴ d_j.

The inverse of the 2 × 2 Bloch matrix gives the raw bead variances of the odd and even slices:

    ⟨x_odd²⟩ = (2τ / (mM)) Σ_φ (2 + u₂) / D(φ),    ⟨x_even²⟩ = (2τ / (mM)) Σ_φ (2 + u₁) / D(φ).

For N bosons with pair potential κ r²/2 the centre of mass is a Chin ring at ω = 1 and the N - 1
relative modes are Chin rings at ω′ = √(1 + Nκ), as in §17. For rotation in the plane, the
two-site cell has 2 cosh ψ = (2 + u₁)(2 + u₂) - 2, so the cycle determinant is
2 cosh((kM/2) ψ) - 2 cosh(kβω), matching §15 with cell count kM/2 and effective angle ψ.

**Positions.** Adding a source η A(x) to V enters U_j as η [c_j A + 2 d_j τ²λ F·∇A], where F = ∇V
(or the total force with coupled forces). Thus slice j carries the weight c_j (averaging to 1
over even M) and the shifted bead position

    x̃_{j,p} = x_{j,p} + (2 d_j / c_j) τ²λ F_{j,p},

wrapped into the box. `Density`, `PairDistance`, `StructureFactor` and the local profile of
`WindingSuperfluidFraction` weight slice j by c_j and read `observed_slice(s, j)`. In
`RotationalSuperfluidFraction`, the moment of inertia I of §15 is unchanged (since [L_z, V] = 0),
while the classical moment of inertia I_cl = (1/(2λM)) ⟨Σ_j c_j Σ_p |r̃⊥|²⟩ uses the weighted
shifted beads, so both I and I_cl are fourth order and 1 - I/I_cl is exact at finite M.

**Validated by** `test/scenarios/chin.jl` and `test/scenarios/chin_complete.jl`: τ⁴ convergence of
the exact finite-M energy, shifted variance ⟨x̃²⟩, rotational superfluid fraction and three-boson
interacting energy; one-step operator accuracy against the Mehler kernel; canonical and worm
stationarity (`Displace`, `Reshape`, `Permute`, `OpenClose`, `AdvanceRecede`, `Swap`) each
dominating the chain; `Density`, `PairDistance`, `RotationalSuperfluidFraction` and `StructureFactor`
against exact finite-M references; 2- and 3-boson `HarmonicInteraction` (canonical, worm and
`GrandCanonical`) against exact finite-M references; ring-trap P(G) and `GreensFunction` (with
end regrowth), and free-torus `CondensateFraction`, `OneBodyDensityMatrix` and `RegionDensityMatrix`.

## 24. Chains side by side (`Chains`)

A `Chains` batch runs R chains of one setup at once, on CPU threads or one GPU work-item per
chain, and each chain is a `System` whose arrays are views into the batch (ADR 0087). Two
things differ from a system of its own: where the random numbers come from, and that the
chains share the draws that do not depend on the configuration. Neither changes what a
chain samples.

**Streams.** Every draw of chain c takes one block of Philox4x32-10 (Salmon et al., SC11),
the bijection n ↦ philox((n, c), k) of a 128-bit counter under a 64-bit key k derived from
the seed: the 64-bit block number n is the chain's draw count, the 64-bit stream label is c,
and the shared stream of the choices has the label 0. A uniform is the top 52 bits of the
first 64 output bits as the mantissa of a number in [1, 2), minus one, which is exact; a
normal deviate is the Box–Muller transform of the two halves of one block,
√(-2 ln u) cos(2πv) with u ∈ (0, 1] and v ∈ [0, 1). The counter of a
chain only increases and is stored with the chain, so no (key, counter, label) is used
twice and a chain stopped at counter n continues exactly as if it had not stopped. Integers
and uniforms are the same bits on every device; normal deviates pass through ln, √ and
cos(π·), which a GPU evaluates with its own library, so two devices can differ in their last
bits (see the validation below).

**Shared choices.** At every step all chains read the same values from the shared stream S
for the choices that do not depend on the configuration: the move i (probability wᵢ/Σw,
§2), and the indices of its proposal: the particle whose cycle `Displace` moves (§4), the
window (p₀, j₀, m) of `Reshape` (§5) and the start (n₁, j₀) of `Permute` (§6). Each chain
draws the rest (displacements, bridges, n₂, the Metropolis uniform) from its own stream.

1. *Each chain is stationary given the shared draws.* Fix the shared values c_t of step t.
   The kernel K_{c_t} of a chain is then the kernel of move i_t with its indices fixed, and
   it satisfies detailed balance with respect to π by itself: the reverse proposal has the
   same indices, because `Displace` keeps the cycle of the chosen particle, `Reshape` the
   permutation that defines its window, and `Permute` returns along the same (n₁, j₀); the
   selection probabilities of the indices, which §4 to §6 cancel between the two
   directions, are those of c_t in both. So π K_{c_t} = π for every c_t, and a chain started
   in π stays in π whatever the shared sequence is. Averaged over S, the kernel of step t is
   the mixture Σᵢ (wᵢ/Σw) Kᵢ of §2 with uniform indices, the kernel of a system of its own.
2. *The chains are independent where it matters.* Given S the chains use disjoint streams,
   so they are independent. In equilibrium E[f(X_t^a) | S] = π(f) for every chain a and
   time t (point 1), so for chains a ≠ b

       Cov(f(X_t^a), g(X_u^b)) = E[Cov(f, g | S)] + Cov(E[f | S], E[g | S]) = 0 + 0,

   and the chain means are uncorrelated: the error from their spread is valid. Before
   equilibrium E[f(X_t^a) | S] depends on S, so all chains relax along the same sequence of
   moves and a bias left by too short a thermalisation is common to them; averaging over
   chains does not remove it. The thermalisation of each chain must be long enough by
   itself, as for a system of its own.
3. *What the shared draws may depend on.* The value and the number of the draws from S must
   not depend on the configuration of any chain, or point 1 fails (a choice correlated with
   the state is a state-dependent proposal without its correction). They may depend on fixed
   numbers: N, which is fixed in the canonical ensemble, M, and the move sizes, which are
   frozen in `measure!`. The window length m of `Reshape` is drawn from 2..m̄ with the tuned
   m̄ of each chain, one shared 64-bit value mapped to a range of its own per chain; the range
   sampler takes a second value with probability below m̄/2⁶⁴, so the chains consume S in
   step. The grand-canonical ensemble, where N varies, and the worm moves, whose choices
   depend on the sector, draw everything from the chain's own stream.

**Validated by** `test/moves/chains.jl`: the known-answer vectors of Random123 for
Philox4x32-10; a chain of a batch keeps every invariant of `check_invariants`; a batch
resumed from its counters reproduces an uninterrupted one bit for bit; and the energy of
two trapped particles with a harmonic pair interaction from a batch with shared choices
agrees with the exact finite-M value, as does the batch with choices of its own, and so does
the energy of three trapped bosons with `Permute` dominating the shared schedule.

## 25. Population annealing

Population annealing evolves an ensemble of R canonical replicas along an inverse-temperature
schedule β₀, β₁, ..., β_K at fixed bead count M (time step τ_k = β_k / M) to equilibrate
at β_K and estimate the finite-M partition-function ratio Z_M(β_K) / Z_M(β₀) (ADR 0090).

**Exact finite-M weight ratio.** In the canonical Z sector, the finite-M partition function
is Z_M(β) = (1/N!) Σ_{π ∈ S_N} ∫ dX W_M(X, π; β), with configuration weight

    ln W_M(X, π; β) = -(dNM/2) ln(4πλτ)
                      + Σ_{p=1}^N Σ_{j=1}^M ln ρ̃₀(x_{p,j}, x_{succ(p,j)}; τ)
                      - S_pot(X; τ) + S_pair(X, π; τ),

where ln ρ̃₀ is `torus_log_propagator` (the free propagator on the torus without its
normalisation factor), S_pot(X; τ) = τ Σ_{p,j} V(x_{p,j}) for `Primitive` (with the
additional (τ³λ/12) Σ |∇V|² or (τ³λ/12) Σ_j Σ_p |F_{p,j}|² term for `TakahashiImada`),
and S_pair(X, π; τ) = Σ_j Σ_{p<q} u_pair(p, q, j; τ) is the sum of `pair_action` over all
distinct pairs.

Between stage k - 1 (τ_{k-1} = β_{k-1}/M) and stage k (τ_k = β_k/M), the importance
log-weight of replica c is

    ln w_c = ln W_M(X_c, π_c; β_k) - ln W_M(X_c, π_c; β_{k-1})
           = (dNM/2) ln(τ_{k-1} / τ_k)
             + Σ_{p,j} [ln ρ̃₀(x_{p,j}, x_{succ(p,j)}; τ_k) - ln ρ̃₀(x_{p,j}, x_{succ(p,j)}; τ_{k-1})]
             - [S_pot(X_c; τ_k) - S_pot(X_c; τ_{k-1})]
             + [S_pair(X_c, π_c; τ_k) - S_pair(X_c, π_c; τ_{k-1})].

The normalisation term (dNM/2) ln(τ_{k-1}/τ_k) cancels in expectations at fixed β, but is
required for the partition-function ratio: under the equilibrium distribution
P_{k-1}(X, π) = W_M(X, π; β_{k-1}) / Z_M(β_{k-1}),

    E_{k-1}[w] = (1 / Z_M(β_{k-1})) (1/N!) Σ_π ∫ dX W_M(X, π; β_{k-1}) [W_M(X, π; β_k) / W_M(X, π; β_{k-1})]
               = Z_M(β_k) / Z_M(β_{k-1}).

**Normalisation and free-energy estimator.** With m = max_c ln w_c, the stage normalisation
is computed stably as

    ln Q_k = m + ln((1/R) Σ_{c=1}^R exp(ln w_c - m)).

The telescoping sum Σ_{k=1}^K ln Q_k estimates ln(Z_M(β_K) / Z_M(β₀)), and
Δ(βF) = β_K F_M(β_K) - β₀ F_M(β₀) = -ln(Z_M(β_K) / Z_M(β₀)) is estimated by -Σ_{k=1}^K ln Q_k.

**Resampling and family-size diagnostics.** Given normalised weights p_c = exp(ln w_c - m) /
Σ_a exp(ln w_a - m), systematic resampling draws one U ~ Uniform[0, 1) and selects parent
`parents[i]` as the smallest c with Σ_{a=1}^c p_a ≥ (U + i - 1)/R for i = 1, ..., R.
Tracking the ancestor f ∈ 1..R of each replica from stage 0 yields family counts n_f with
Σ_f n_f = R, the mean-square family size ρ_t = R Σ_f (n_f/R)², and the entropic family
size ρ_s = R exp(Σ_{f: n_f > 0} (n_f/R) ln(n_f/R)), satisfying 1 ≤ ρ_s ≤ ρ_t ≤ R.
After resampling, each replica's configuration caches are refreshed for τ_k and equilibrated
with frozen move sizes (`tune = false`), preserving detailed balance at β_k.

**Validated by** `test/moves/population_annealing.jl`: exact finite-M Δ(βF) and final
equilibrium energy for 1D and 2D harmonic oscillators and a 2D interacting harmonic boson
pair against `harmonic_boson_ladder` and `exact_energy_2`; agreement between
`KernelEx(HostLoop())` and `KernelEx(KernelAbstractions.CPU())`; bit-identical `SerialEx`
and `ThreadedEx` runs with `TakahashiImada`; family-size bounds and identity schedule;
`check_invariants` on all replicas; and boundary `ArgumentError` checks.

## 26. Multi-Try Metropolis (`MultiTryDisplace`)

`MultiTryDisplace(step; trials = K)` extends `Displace` (§4) with the Multi-Try Metropolis
algorithm of Liu, Liang and Wong (2000) and its parallel formulation of Calderhead (2014).

**Proposal.** Given the current configuration X with target weight π(X):
1. Pick a particle uniformly, selecting its permutation cycle C with probability |C|/N.
2. Draw K independent displacements δ₁, …, δ_K uniformly from [-Δ, Δ]^d with Δ ≤ L/2, giving
   trial configurations Y_k = wrap(X + δ_k) (translating every bead of C by δ_k, leaving all
   other cycles unchanged). Evaluate the relative weight of each trial:

       w(Y_k) = π(Y_k) / π(X) = exp(Δ ln π(Y_k)),

   where Δ ln π(Y_k) is the exact potential, force (under `TakahashiImada`), and pair-action
   change of §4, with w(Y_k) = 0 whenever any link hits a hard-core overlap (Δ ln π(Y_k) = -∞).
   If every w(Y_k) = 0, reject immediately. Otherwise select Y = Y_j with probability

       p_j = w(Y_j) / Σ_{k=1}^K w(Y_k).

   The implementation selects j in a single pass with exact online weighted reservoir sampling
   using `logaddexp` in log-space.
3. Draw K - 1 independent reference displacements δ₁*, …, δ_{K-1}* uniformly from [-Δ, Δ]^d
   around Y, giving X_m* = wrap(Y + δ_m*) for m = 1, …, K - 1, and set X_K* = X (whose
   relative weight is w(X_K*) = 1, Δ ln π(X_K*) = 0). Evaluate w(X_m*) = exp(Δ ln π(X_m*))
   relative to X.
4. Accept Y with probability

       A(X → Y) = min(1, (Σ_{k=1}^K w(Y_k)) / (Σ_{m=1}^K w(X_m*))),

   evaluated in log-space as `metropolis(rng, log Σ_Y - log Σ_X)` without `@fastmath`.

**Detailed balance.** Let T(X, Y) = (2Δ)^{-d} 𝟙(|Y - X|_∞ ≤ Δ) denote the symmetric box
proposal on cycle C, so T(X, Y) = T(Y, X). Because any of the K trial slots can yield the
selected state Y, the joint probability density of selecting cycle C, proposing Y = Y_j along
with auxiliary trials Y_{-j} = {Y_k : k ≠ j} and reference points X_{-K}* = {X_1*, …, X_{K-1}*},
and accepting Y is

    π(X) · (|C|/N) · K T(X, Y) (∏_{k≠j} T(X, Y_k)) · (π(Y) / Σ_{k=1}^K π(Y_k))
         · (∏_{m=1}^{K-1} T(Y, X_m*)) · min(1, (Σ_{k=1}^K π(Y_k)) / (Σ_{m=1}^K π(X_m*)))

    = (|C|/N) · K π(X) π(Y) T(X, Y) (∏_{k≠j} T(X, Y_k)) (∏_{m=1}^{K-1} T(Y, X_m*))
         · min(1 / Σ_{k=1}^K π(Y_k), 1 / Σ_{m=1}^K π(X_m*)),

where the common factor 1/π(X) cancels in both the selection probability and the acceptance
ratio. Because the cycle structure and |C|/N are unchanged by a rigid translation and
T(X, Y) = T(Y, X), exchanging (X, Y_{-j}) ↔ (Y, X_{-K}*) leaves this expression strictly
invariant. Integrating over the auxiliary sets Y_{-j} and X_{-K}* establishes detailed
balance for the marginal transition kernel in both Z and G sectors and in both `Canonical`
and `GrandCanonical` ensembles. When Σ_k w(Y_k) = 0, rejection preserves detailed balance
because the reverse transition from a zero-weight state has π(Y) = 0.

**Validated by** `test/moves/gpu_worm_warp_multitry.jl`: stationarity with `MultiTryDisplace`
dominating the chain (weight 9) against exact finite-M `exact_energy_2` (`ThermodynamicEnergy`
and `VirialEnergy`), exact numerical agreement between `HostLoop`, 1-thread `KernelEx`, and
workgroup-per-chain `KernelEx` across dense harmonic, pruned `ContactInteraction` + `CellList`,
`HardCorePotential` (`-Inf` rejection), and `TakahashiImada`, plus `write_state`/`read_state!`
round-trip and JET inference checks.

## 27. Rejection-free lifted event-chain worldline move (`EventChainDisplace`)

`EventChainDisplace(chain_length; weight = 1.0)` implements continuous-time lifted Event-Chain
Monte Carlo (Michel, Kapfer and Krauth, J. Chem. Phys. 140, 054116 (2014); Krauth, Front.
Phys. 9, 663457 (2021); ADR 0108) for closed worldline configurations (`Sector.Z`) in a
translation-invariant periodic box (`NoPotential()`, `Primitive()` action).

### Lifted state space and kinetic invariance

Let the permutation P decompose the N particles into N_c(P) disjoint cycles C_1, ..., C_{N_c}.
Under `NoPotential()` and `Primitive()`, the target configuration weight in `Sector.Z` is

    π(R, P) ∝ exp(-S_kin(R, P) - Σ_{1 ≤ p < q ≤ N} E_{pq}(R)),

where E_{pq}(R) = -Σ_{j=1}^M u_{pq,j}(R) is the negative pair action summed over all M links
of the pair (p, q).

Displacing an entire permutation cycle C_a rigidly along a unit axis vector v = σ e_α
(α ∈ {1, ..., d}, σ ∈ {-1, +1}) by scalar distance s ≥ 0,

    r_{p,j}(s) = wrap(r_{p,j} + s v, L)    for all p ∈ C_a, j ∈ {1, ..., M},

leaves every kinetic link vector (including the slice-M closing link to P(p) ∈ C_a) and every
intra-cycle separation r_{p,j} - r_{p',j} (p, p' ∈ C_a) strictly invariant. Only inter-cycle
pair energies E_{C_a, C_b}(s) = Σ_{p ∈ C_a} Σ_{q ∈ C_b} E_{pq}(s) (b ≠ a) vary with s, and
because each link depends only on relative coordinates r_{p,j} - r_{q,j},

    ∂_{x_{C_a, v}} E_{pq,j} = -∂_{x_{C_b, v}} E_{pq,j},

where ∂_{x_{C, v}} denotes the directional derivative along rigid translation of cycle C by v.

### Exact global balance with uniform cycle lifting

Extend the state space to (R, P, C_a) with active cycle C_a ∈ {C_1, ..., C_{N_c}}, moving at
unit speed along fixed v and transferring activity to another cycle C_b (b ≠ a) at rate
λ_{C_a → C_b}(R). Define the lifted stationary distribution to be uniform over the N_c(P)
cycles:

    π̃(R, P, C_a) = π(R, P) / N_c(P).

The continuous-time continuity (global balance) equation is

    ∂_{x_{C_a, v}} π̃(R, P, C_a) + Σ_{b ≠ a} [ π̃(R, P, C_a) λ_{C_a → C_b}(R) - π̃(R, P, C_b) λ_{C_b → C_a}(R) ] = 0.

Because 1 / N_c(P) is identical for all cycles C_a and C_b of the same permutation P, it
cancels cleanly, leaving

    -Σ_{b ≠ a} ∂_{x_{C_a, v}} E_{C_a, C_b} + Σ_{b ≠ a} [ λ_{C_a → C_b}(R) - λ_{C_b → C_a}(R) ] = 0.

With the factorised Metropolis rate decomposed per inter-cycle pair and per bead/link factor f,

    λ_{p → q}(R) = Σ_f max(0, ∂_{x_{p, v}} E_{pq,f}(R)),
    λ_{C_a → C_b}(R) = Σ_{p ∈ C_a} Σ_{q ∈ C_b} λ_{p → q}(R),

the antisymmetry ∂_{x_{q, v}} E_{pq,f} = -∂_{x_{p, v}} E_{pq,f} and the identity
max(0, y) - max(0, -y) = y yield

    λ_{C_a → C_b}(R) - λ_{C_b → C_a}(R) = Σ_{p ∈ C_a} Σ_{q ∈ C_b} Σ_f ∂_{x_{p, v}} E_{pq,f} = ∂_{x_{C_a, v}} E_{C_a, C_b}

for every pair of distinct cycles (C_a, C_b). Global balance therefore holds identically for any
permutation cycle structure. Note that selecting the initial particle uniformly among N would
weight cycle C by |C| / N instead of 1 / N_c, violating the cancellation when |C_a| ≠ |C_b|;
`EventChainDisplace` therefore enumerates the N_c cycles of `s.next` and draws the starting
cycle uniformly with probability 1 / N_c. Integrating the lifted Markov semigroup for fixed
displacement ℓ = `chain_length` and discarding the lifting label preserves the marginal
distribution π(R, P), and the move is rejection-free (acceptance probability 1).

### Exact event sampling and periodic wrapping

By memorylessness of the inhomogeneous Poisson process of event times along the ray, capping
each ray segment at s_cap = min(ℓ_rem, L/2) is exact and ensures that each bead's minimum-image
coordinate x_j(s) = wrap(x_{j,0} + s, L) wraps across ±L/2 at most once. On each non-wrapping
segment, every factor proposes an independent event distance s_f:

1. **Analytic inversion (`HarmonicInteraction`, `HardRodInteraction`):** E_{pq,f}(s) is
   quadratic (or a monotone function of a quadratic for 1D hard rods), so drawing
   ΔE ~ Exp(1) and solving ∫ max(0, E'(s)) ds = ΔE has a closed-form solution.
2. **Piecewise-monotone inversion (`PrimitivePairInteraction{AzizPotential}`):** The radial
   potential has a unique minimum r_min ∈ (0, rmax], yielding at most two strictly increasing
   intervals along each bead's chord (repulsive core x ∈ [-h_min, 0] and attractive tail
   x ∈ [h_min, h_max]), inverted to machine precision by safeguarded Newton-bisection. For
   `CutoffMode.Hard`, any upward step discontinuity ΔE_jump > 0 at r = rmax contributes an
   atomic event probability 1 - exp(-ΔE_jump) (triggering at the boundary if ΔE ≤ ΔE_jump,
   otherwise subtracting ΔE_jump from the remaining budget).
3. **Rigorous local-bound Lewis-Shedler thinning (`PairPotentialPropagator`,
   `ContactPropagator`):** Active links are restricted to the interval intersection where both
   endpoints lie inside (a, rmax], with exact hard-core collision bounds s_core and exact
   upward boundary-jump tests at entry and exit. Inside the active interval, exact analytical
   ray derivatives dE/ds are thinned against provable local upper bounds M_local on
   [s, s + Δs] derived from directional finite differences of the cubic/bilinear table and
   exact core-gap bounds on `wall_log_weight` (or 1 + R G for `ContactPropagator`), giving
   zero discretization error.

When `CellList` is active, partner search sweeps cell slabs along v within the transverse
interaction tube and stops as soon as the next slab's minimum possible longitudinal approach
exceeds the current earliest event s*.

**Validated by** `test/moves/event_chain.jl` and `test/quality/inference.jl`: exact finite-M
stationarity with `EventChainDisplace` dominating the chain against `Displace` on 2D/3D
hard-core bosons (including superfluid exchange cycles `PermutationCycles` and
`WindingSuperfluidFraction`, and 3D `CellList` with `cache_pairs = false`), 2D
`ContactInteraction`, 3D bulk $^4\text{He}$ (`AzizPotential`, `CutoffMode.ShiftedForce`,
matching both `ThermodynamicEnergy` and `CentroidVirialEnergy`), `HarmonicInteraction`, and
`HardRodInteraction`, plus `check_invariants`, `state_io` round-trip, `Chains(HostLoop())`,
and JET inference checks.

---

## 28. Checkerboard spatial domain decomposition (`CheckerboardEx`)

**Goal.** Parallelise Metropolis updates *within* a single chain (or a small replica batch
$R = 1\text{--}16$) at ultra-large particle counts ($N = 10^3\text{--}65536$) on GPUs and
multicore CPUs while preserving exact finite-$M$ detailed balance (Anderson et al., CPC 184,
1524 (2013), arXiv:1211.1646; HOOMD-blue, arXiv:1509.04692).

**Spatial decomposition and $2^d$-coloring.** Consider a periodic cubic box $[-L/2, L/2)^d$
($d \in \{1, 2, 3\}$) with a short-range pair interaction of finite cutoff $r_{\mathrm{cut}}$
(exact zero beyond $r_{\mathrm{cut}}$ on a time slice: `NoInteraction`, `PrimitivePairInteraction`
with `rmax`, `ContactInteraction`, `PairPotentialInteraction`, or `ScaledInteraction` thereof)
under the `Primitive` action in the `Canonical` Z-sector. Partition each axis into an even number
$n_c \ge 4$ of equal-width cells of width $h = L / n_c > r_{\mathrm{cut}}$ and shift the cell
grid by a uniform random origin $\vec{\xi} \in [0, L)^d$ at the start of each sweep:

    c_α(x; ξ) = ⌊ mod(x_α + L/2 - ξ_α, L) / h ⌋ ∈ {0, 1, ..., n_c - 1}.

Partition the $n_c^d$ cells into $2^d$ disjoint colors by coordinate parity
$(c_1 \bmod 2, \dots, c_d \bmod 2)$. Because $n_c \ge 4$ is even, any two distinct cells of the
same color are separated along at least one periodic axis by at least one full cell width
$h > r_{\mathrm{cut}}$. Consequently, no two beads in distinct cells of the same color can
interact, and all $n_c^d / 2^d$ cells of a given color are updated concurrently with zero data
races. Moreover, because $n_c \ge 4$, the $3^d$ periodic neighboring cells of any cell are
strictly distinct.

**Non-adjacent imaginary-time slice grouping.** Under the `Primitive` action, updating bead
$(p, j)$ on slice $j$ couples only to adjacent slices $j - 1$ and $j + 1 \pmod M$ (via the two
kinetic springs and, for pair-product propagators, links $j - 1 \to j$ and $j \to j + 1$).
Partitioning $1, \dots, M$ into non-adjacent groups (two groups for even $M$: even slices then
odd slices; three groups for odd $M \ge 3$: even slices $2, 4, \dots, M - 1$, odd slices
$1, 3, \dots, M - 2$, and slice $M$) allows all slices in a group to be updated simultaneously
in a single kernel launch per color, multiplying GPU occupancy by $\lfloor M/2 \rfloor$ and
reducing launch count from $M \cdot 2^d$ to $2 \cdot 2^d$ per sweep for even $M$.

**Single-bead checkerboard update (exact detailed balance).** Within each active cell
$C = (c_1, \dots, c_d)$ on slice $j$, the owning work-item iterates deterministically over the
beads $(p, j)$ in $C$ using a counter-based Philox4x32-10 stream keyed by
`(key, cell, slice, sweep, chain)`. Let $a = r_{p_{\mathrm{prev}}, j-1}$ and
$b = r_{p_{\mathrm{next}}, j+1}$ be the adjacent beads along the worldline (fixed throughout the
slice group).

1. **Proposal:** Propose $x'$ from the exact 2-link torus Lévy bridge between $a$ and $b$,
   drawing each coordinate's winding image $k_\alpha$ with exact weight
   $\exp(-(\Delta_\alpha + k_\alpha L)^2 / (8\lambda\tau))$ and sampling
   $x'_\alpha = \mathrm{wrap}(a_\alpha + \tfrac{1}{2}(\Delta_\alpha + k_\alpha L) + \sqrt{\lambda\tau}\,z_\alpha, L)$,
   $z_\alpha \sim \mathcal{N}(0, 1)$. Its exact proposal density on the torus is

       T_bridge(x' | a, b) = ρ_0(a, x'; τ) ρ_0(x', b; τ) / ρ_0(a, b; 2τ).

2. **Symmetric cell-boundary rejection:** Evaluate $C' = \mathrm{cell}_\xi(x')$. If $C' \neq C$,
   reject immediately. Because $x \in C$ already, the indicator $\mathbb{1}[x' \in C]$ is
   strictly symmetric between $x \to x'$ and $x' \to x$.
3. **Metropolis-Hastings acceptance:** When $x' \in C$, evaluate the external potential change
   and the pair-action change against all $q \neq p$ in the $3^d$ neighboring cells of $C$ on
   slice $j$ (skipping any $q$ with both $|x - r_{q,j}| > r_{\mathrm{cut}}$ and
   $|x' - r_{q,j}| > r_{\mathrm{cut}}$, where the pair action is exact zero). Accept with

       A(x → x') = min(1, exp(-τ (V(x') - V(x)) + ΔU_pair(j - 1) + ΔU_pair(j))),

   evaluated in `Float64` without `@fastmath` (`-Inf` on hard-core overlap rejects outright).
   The free propagators $\rho_0(a, x'; \tau)\rho_0(x', b; \tau)$ cancel identically in the
   Hastings ratio:

       π(x) T_bridge(x' | a, b) 𝟙[x' ∈ C] A(x → x') = π(x') T_bridge(x | a, b) 𝟙[x ∈ C] A(x' → x).

**Whole-worldline checkerboard `Displace` (exact detailed balance).** To eliminate $O(M^2)$
center-of-mass slowing at large $M$, an optional whole-worldline checkerboard pass bins
worldlines by their center bead $r_{p, j_c}$ into an even grid $n_{c,\mathrm{wl}} \ge 4$ with
cell width $h_{\mathrm{wl}} > r_{\mathrm{cut}} + 2 R_{\max}$ (where
$R_{\max} = \max_q \mathrm{radius}[q]$). For each 1-cycle worldline (`next[p] == p`) in cell
$C$, a rigid shift $\delta \sim \mathrm{Uniform}([-\Delta, \Delta]^d)$ is proposed, rejected
immediately if $\mathrm{cell}_\xi(r_{p, j_c} + \delta) \neq C$, and otherwise accepted with
standard Metropolis probability over its $M$ beads against the $3^d$ neighboring cells. Because
rigid translations preserve every worldline's radius and permutation cycle, $R_{\max}$ and
$n_{c,\mathrm{wl}}$ are invariant across the entire pass, preserving exact detailed balance.
Reversing the color order on alternating sweeps and redrawing $\vec{\xi} \in [0, L)^d$ every
sweep ensures ergodicity across cell boundaries.

**Validated by** `test/moves/gpu_checkerboard.jl`: boundary validation (`ArgumentError`), exact
numerical agreement (`rtol = 1e-12`) between `CheckerboardEx(HostLoop())` and
`CheckerboardEx(KernelAbstractions.CPU())`, and exact finite-$M$ stationarity (energy and pair
correlation $g(r)$) against analytic `exact_energy_1` and serial `System` in 2D and 3D across
`ContactInteraction`, `HardCorePotential`, and bulk $^4\text{He}$ `AzizPotential`
(`CutoffMode.ShiftedForce`).

---

## 29. Checkerboard-parallel bosonic permutations and parallel observables (`CheckerboardEx`)

**Goal.** Extend `CheckerboardEx` (§28) from distinguishable Boltzmannons to full bosonic
superfluidity at ultra-large $N$ ($N = 10^3\text{--}32768$) by adding: (1) checkerboard-parallel
bosonic 2-particle permutation passes with exact finite-$M$ detailed balance, and (2) on-device
parallel $O(N M)$ evaluation of `WindingNumber`, `WindingSuperfluidFraction`,
`CentroidVirialEnergy`, and `PairCorrelation` $g(r)$.

### Checkerboard-parallel bosonic 2-particle permutations (`permute_sweeps`, `permute_slices`)

Fix a closing permutation window of $m \in \{1, \dots, \max(1, M - 1)\}$ links ending at slice
$1$ across the closing link $M \to 1$, starting at slice $j_0 = M - m + 1$. On a freshly shifted
$2^d$-color spatial grid with even $n_c \ge 4$, cell width $h = L / n_c > r_{\mathrm{cut}}$, and
uniform shift $\vec{\xi} \in [0, L)^d$, build the per-slice cell lists for slices $1 \dots M$.

For each cell $C$ of color $c \in \{0, \dots, 2^d - 1\}$, define the **eligible set**

    E(C) = { p ∈ {1, ..., N} : cell_ξ(r_{p, j}) = C for all j ∈ {j_0, j_0 + 1, ..., M} }.

When $m = 1$ ($j_0 = M$), $E(C)$ is simply the set of all particles whose slice-$M$ bead lies in
$C$. Let $k = |E(C)|$. If $k < 2$, cell $C$ performs no updates. Otherwise, the work-item owning
cell $C$ executes $k$ sequential pair-swap proposals driven by a register-only counter-based
Philox4x32-10 stream keyed by `(key, cell, pass, sweep, chain)`:

1. **Uniform pair selection:** Draw an ordered pair $(p, q)$ of distinct particles uniformly from
   $E(C)$ with probability $1 / (k(k - 1))$. Let $p' = \mathrm{next}[p]$ and
   $q' = \mathrm{next}[q]$ be their current slice-$1$ successors ($p \neq q \implies p' \neq q'$
   because $\mathrm{next}$ is a bijection on $\{1, \dots, N\}$). Set $a_p = r_{p, j_0}$,
   $a_q = r_{q, j_0}$, $b_p = r_{p', 1}$, and $b_q = r_{q', 1}$.
2. **Link swap and torus Lévy bridge proposal:** Propose swapping the closing links
   $\mathrm{next}'[p] = q'$, $\mathrm{next}'[q] = p'$ (and $\mathrm{prev}'[q'] = p$,
   $\mathrm{prev}'[p'] = q$). For $m \ge 2$, redraw the $m - 1$ interior beads
   $j \in \{j_0 + 1, \dots, M\}$ of $p$ from the exact $m$-link torus Lévy bridge
   $a_p \to b_q$ and of $q$ from $a_q \to b_p$:

       T_bridge(x'_p, x'_q | a_p, a_q, b_p, b_q) =
           [Π_{l=1}^m ρ_0(x'_{p,l-1}, x'_{p,l}; τ) / ρ_0(a_p, b_q; mτ)]
         × [Π_{l=1}^m ρ_0(x'_{q,l-1}, x'_{q,l}; τ) / ρ_0(a_q, b_p; mτ)].

   For $m = 1$, no beads move ($x'_p = x_p$, $x'_q = x_q$).
3. **Symmetric cell-boundary rejection:** For $m \ge 2$, if any proposed interior bead
   $x'_{p, j}$ or $x'_{q, j}$ ($j \in \{j_0 + 1, \dots, M\}$) satisfies
   $\mathrm{cell}_\xi(x') \neq C$, reject immediately. Because $p, q \in E(C)$ already have all
   their old beads on slices $j_0 \dots M$ in $C$, the indicator
   $\mathbb{1}[\text{all } x'_p, x'_q \in C]$ is strictly symmetric between $X \to X'$ and
   $X' \to X$, and the eligible set $E(C)$ (hence $k = |E(C)|$) is invariant under every
   accepted swap.
4. **Metropolis-Hastings acceptance:** When all proposed interior beads lie in $C$, accept with

       A(X → X') = min(1, exp(Δ ln ρ_0 - τ ΔV_int + ΔU_pair)),

   where all $2m$ single-link kinetic propagators cancel identically leaving

       Δ ln ρ_0 = ln ρ_0(a_p, b_q; mτ) + ln ρ_0(a_q, b_p; mτ)
                - ln ρ_0(a_p, b_p; mτ) - ln ρ_0(a_q, b_q; mτ),

   $\Delta V_{\mathrm{int}} = \sum_{j=j_0+1}^M [V(x'_{p,j}) - V(x_{p,j}) + V(x'_{q,j}) - V(x_{q,j})]$
   (zero for $m = 1$), and $\Delta U_{\mathrm{pair}}$ is the exact pair-action change against
   each other and against all $w \notin \{p, q\}$ in the $3^d$ neighboring cells of $C$ on each
   affected slice (zero identically for `NoInteraction` and for `PrimitivePairInteraction` at
   $m = 1$; for pair-product propagators, `beyond_table` guarantees zero contribution whenever
   the slice-$j$ separation exceeds $r_{\mathrm{cut}}$). Evaluated in `Float64` without
   `@fastmath`; `-Inf` on hard-core overlap rejects outright.

**Exact detailed balance and race freedom.** Because $T(X \to X') / T(X' \to X)$ has identical
pair-selection probability $1/(k(k - 1))$, identical cell-confinement indicator, and exact
cancellation of all $2m$ single-link kinetic propagators, detailed balance holds identically:

    π(X) T(X → X') A(X → X') = π(X') T(X' → X) A(X' → X).

Across distinct cells $C_1, C_2$ of the same color $c$: (i) every modified bead lies strictly in
its owning cell $C_i$, separated from $C_j$ ($i \neq j$) by at least $h > r_{\mathrm{cut}}$, so
no modified beads in distinct same-color cells interact and per-slice cell lists remain
invariant; (ii) the sets $E(C_i)$ are pairwise disjoint, and because $\mathrm{next}$ is a
bijection, the modified link entries `next[p]`, `next[q]`, `prev[next[p]]`, `prev[next[q]]` are
strictly disjoint across all cells, guaranteeing zero data races. Reversing the color order on
alternating sweeps and redrawing $\vec{\xi} \in [0, L)^d$ each pass ensures ergodicity across
cell boundaries and all permutation and winding sectors.

When `permute_slices = 0` (auto), `CheckerboardEx` selects the largest
$m \in \{1, \dots, \min(M - 1, 8)\}$ satisfying $\sqrt{2\lambda m \tau} \le 0.35 (L / n_c)$ (or
$1$ for $M = 1$), balancing multi-slice bridge acceptance against cell-confinement probability.

### On-device parallel observables in `CheckerboardEx`

All four large-$N$ observables run on-device in $O(N M)$ time without falling back to serial
1-work-item-per-chain loops:

- **`WindingNumber` and `WindingSuperfluidFraction` (`GlobalWinding`):** One work-item per
  `(chain, particle)` accumulates the $M$ minimum-image link displacements and maximum link
  reach along each axis in parallel (`R * N` threads), followed by a 64-lane workgroup reduction
  per chain. When `images_vanish` holds, the integer winding square is evaluated directly; for
  coarse links, lane 1 falls back to the exact image-moment convolution of §13–§14.
- **`CentroidVirialEnergy`:** Unwraps permutation cycles per chain to populate `o.delta` and the
  cycle kinetic term (§23), then evaluates external-potential and pair-virial contributions in
  parallel across all `(chain, slice, cell)` work-items using the per-slice checkerboard cell
  list (skipping pairs beyond $r_{\mathrm{cut}}$, where `pair_value_and_gradient` is exact zero),
  followed by a 64-lane workgroup reduction per chain.
- **`PairCorrelation` $g(r)$:** Launches `R * M * gr_tiles` workgroups of 64 lanes each; each
  workgroup scans a disjoint subset of cells on its `(chain, slice)` across neighbor cells within
  `k_span = floor(rmax * nc / L) + 1` (clamped to the full box when `2 * k_span + 1 >= nc` so
  every cell is visited at most once) with `q > p`, accumulating exact `Int32` bin counts in
  bank-conflict-free `@localmem Int32 (64, 64)` tiles with zero atomics, followed by a 64-lane
  workgroup reduction per chain into `o.profile`.

**Validated by** `test/moves/gpu_checkerboard.jl` and `benchmark/gpu_checkerboard_bosons_benchmark.jl`:
exact numerical agreement (`rtol = 1e-12`) across `HostLoop`, `KernelAbstractions.CPU()`, and
`CUDABackend()` for `m = 1` and `m = 3` permutations and all four parallel observables; exact
finite-$M$ bosonic superfluidity (`WindingSuperfluidFraction`, `WindingNumber`,
`PermutationCycles`, `ThermodynamicEnergy`, `CentroidVirialEnergy`, `PairCorrelation`) against
analytic `free_boson_winding` (2D ideal bosons) and `ThreadedEx` with `Permute` (2D interacting
`ContactInteraction` bosons and 3D bosonic $^4\text{He}$ `AzizPotential`).

---

## 30. Long-range 3D Ewald interactions (Coulomb and aligned dipoles)

In a three-dimensional cubic periodic box of side $L$, bare $1/r$ (Coulomb) and $1/r^3$ (dipolar)
interactions are conditionally convergent and cannot be truncated at $L/2$. Both are evaluated as
exact periodic pair potentials plus a constant per-particle self-energy (ADR 0115; implemented in
`src/ewald.jl`).

### 30.1 Three-dimensional Coulomb Ewald sum

For $N$ unit charges with coupling $g > 0$ in a uniform neutralizing background of density $-N/L^3$,
the total electrostatic energy on a time slice is

$$U_{\mathrm{Coulomb}} = \frac{g}{2}\sum_{\mathbf{n}\in\mathbb{Z}^3}' \sum_{p,q=1}^N \frac{\operatorname{erfc}(\alpha|\mathbf{r}_{pq}+\mathbf{n}L|)}{|\mathbf{r}_{pq}+\mathbf{n}L|} + \frac{g}{2}\frac{4\pi}{L^3}\sum_{\mathbf{k}\neq\mathbf{0}} \frac{e^{-k^2/(4\alpha^2)}}{k^2}\left|\sum_{p=1}^N e^{i\mathbf{k}\cdot\mathbf{r}_p}\right|^2 - g\frac{\alpha}{\sqrt{\pi}}N - \frac{g}{2}\frac{\pi}{\alpha^2 L^3}N^2,$$

where $\mathbf{k} = (2\pi/L)\mathbf{m}$ ($\mathbf{m}\in\mathbb{Z}^3\setminus\{\mathbf{0}\}$).
Expanding $\left|\sum_p e^{i\mathbf{k}\cdot\mathbf{r}_p}\right|^2 = N + 2\sum_{p<q}\cos(\mathbf{k}\cdot\mathbf{r}_{pq})$
and $N^2 = N + 2\sum_{p<q} 1$ separates the total energy identically into a periodic pair sum plus
a single-particle self-energy:

$$U_{\mathrm{Coulomb}} = \sum_{1 \le p < q \le N} V_{\mathrm{Ewald}}^{\mathrm{Coulomb}}(\mathbf{r}_p - \mathbf{r}_q) + N v_{\mathrm{self}}^{\mathrm{Coulomb}},$$

with

$$V_{\mathrm{Ewald}}^{\mathrm{Coulomb}}(\mathbf{r}) = g\left[\sum_{\mathbf{n}\in\mathbb{Z}^3}\frac{\operatorname{erfc}(\alpha|\mathbf{r}+\mathbf{n}L|)}{|\mathbf{r}+\mathbf{n}L|} + \frac{4\pi}{L^3}\sum_{\mathbf{k}\neq\mathbf{0}}\frac{e^{-k^2/(4\alpha^2)}}{k^2}\cos(\mathbf{k}\cdot\mathbf{r}) - \frac{\pi}{\alpha^2 L^3}\right],$$

$$v_{\mathrm{self}}^{\mathrm{Coulomb}} = \frac{g}{2}\left[\sum_{\mathbf{n}\neq\mathbf{0}}\frac{\operatorname{erfc}(\alpha|\mathbf{n}|L)}{|\mathbf{n}|L} + \frac{4\pi}{L^3}\sum_{\mathbf{k}\neq\mathbf{0}}\frac{e^{-k^2/(4\alpha^2)}}{k^2} - \frac{2\alpha}{\sqrt{\pi}} - \frac{\pi}{\alpha^2 L^3}\right] = \frac{g}{2}\frac{\xi_{\mathrm{SC}}}{L},$$

where $\xi_{\mathrm{SC}} \approx -2.83729747948062$ is the simple-cubic Wigner lattice Madelung
constant. By 3D Poisson summation, both $V_{\mathrm{Ewald}}^{\mathrm{Coulomb}}(\mathbf{r})$ and
$v_{\mathrm{self}}^{\mathrm{Coulomb}}$ are identically independent of the splitting parameter $\alpha$.
The gradient entering `CentroidVirialEnergy` is

$$\nabla V_{\mathrm{Ewald}}^{\mathrm{Coulomb}}(\mathbf{r}) = -g\sum_{\mathbf{n}\in\mathbb{Z}^3} B(\alpha, R_{\mathbf{n}})\,\mathbf{R}_{\mathbf{n}} - g\frac{4\pi}{L^3}\sum_{\mathbf{k}\neq\mathbf{0}}\frac{e^{-k^2/(4\alpha^2)}}{k^2}\sin(\mathbf{k}\cdot\mathbf{r})\,\mathbf{k},$$

where $\mathbf{R}_{\mathbf{n}} = \mathbf{r} + \mathbf{n}L$, $R_{\mathbf{n}} = |\mathbf{R}_{\mathbf{n}}|$,
and $B(\alpha, R) = \operatorname{erfc}(\alpha R)/R^3 + (2\alpha/\sqrt{\pi})e^{-\alpha^2 R^2}/R^2$.

### 30.2 Three-dimensional aligned dipolar Ewald sum

For aligned dipoles $\mathbf{d}_p = d\hat{\mathbf{n}}$ ($D = d^2 > 0$), the bare interaction is
$v_{\mathrm{dd}}(\mathbf{r}) = D[1 - 3(\hat{\mathbf{r}}\cdot\hat{\mathbf{n}})^2]/r^3 = -D(\hat{\mathbf{n}}\cdot\nabla)^2(1/r)$
for $r > 0$. Applying $-D(\hat{\mathbf{n}}\cdot\nabla)^2$ to the Coulomb Ewald decomposition and
including the spherical-shell (vacuum) boundary term $+4\pi D/(3L^3)$ yields

$$V_{\mathrm{Ewald}}^{\mathrm{Dipole}}(\mathbf{r}) = D\left[\sum_{\mathbf{n}\in\mathbb{Z}^3}\bigl(B(\alpha, R_{\mathbf{n}}) - (\hat{\mathbf{n}}\cdot\mathbf{R}_{\mathbf{n}})^2 C(\alpha, R_{\mathbf{n}})\bigr) + \frac{4\pi}{L^3}\sum_{\mathbf{k}\neq\mathbf{0}}\frac{(\mathbf{k}\cdot\hat{\mathbf{n}})^2}{k^2}e^{-k^2/(4\alpha^2)}\cos(\mathbf{k}\cdot\mathbf{r}) + \frac{4\pi}{3L^3}\right],$$

where $C(\alpha, R) = -B'(\alpha, R)/R = 3\operatorname{erfc}(\alpha R)/R^5 + (2\alpha/\sqrt{\pi})(2\alpha^2 + 3/R^2)e^{-\alpha^2 R^2}/R^2$.
With spherical-shell boundary conditions:
1. $V_{\mathrm{Ewald}}^{\mathrm{Dipole}}(\mathbf{r}; \hat{x}) + V_{\mathrm{Ewald}}^{\mathrm{Dipole}}(\mathbf{r}; \hat{y}) + V_{\mathrm{Ewald}}^{\mathrm{Dipole}}(\mathbf{r}; \hat{z}) = 0$ identically for all $\mathbf{r}$ (traceless dipole tensor);
2. $\int_{[-L/2,L/2]^3} V_{\mathrm{Ewald}}^{\mathrm{Dipole}}(\mathbf{r})\,d^3r = 0$;
3. the per-particle self-energy $v_{\mathrm{self}}^{\mathrm{Dipole}} = \frac{D}{2}\lim_{\mathbf{r}\to\mathbf{0}}[V_{\mathrm{Ewald}}^{\mathrm{Dipole}}(\mathbf{r})/D - v_{\mathrm{dd}}(\mathbf{r})/D] = 0$ identically in a cubic box (cancelling the $-\frac{2\alpha^3}{3\sqrt{\pi}}D$ Gaussian self-term against the lattice and spherical surface sums).

The spatial gradient is

$$\nabla V_{\mathrm{Ewald}}^{\mathrm{Dipole}}(\mathbf{r}) = D\sum_{\mathbf{n}\in\mathbb{Z}^3}\Bigl[\bigl((\hat{\mathbf{n}}\cdot\mathbf{R}_{\mathbf{n}})^2 D_{\mathrm{ew}}(\alpha, R_{\mathbf{n}}) - C(\alpha, R_{\mathbf{n}})\bigr)\mathbf{R}_{\mathbf{n}} - 2(\hat{\mathbf{n}}\cdot\mathbf{R}_{\mathbf{n}})C(\alpha, R_{\mathbf{n}})\hat{\mathbf{n}}\Bigr] - D\frac{4\pi}{L^3}\sum_{\mathbf{k}\neq\mathbf{0}}\frac{(\mathbf{k}\cdot\hat{\mathbf{n}})^2}{k^2}e^{-k^2/(4\alpha^2)}\sin(\mathbf{k}\cdot\mathbf{r})\,\mathbf{k},$$

with $D_{\mathrm{ew}}(\alpha, R) = -C'(\alpha, R)/R = 15\operatorname{erfc}(\alpha R)/R^7 + (2\alpha/\sqrt{\pi})(15/R^6 + 10\alpha^2/R^4 + 4\alpha^4/R^2)e^{-\alpha^2 R^2}$.

### 30.3 Self-energy in `GrandCanonical` and `CentroidVirialEnergy`

Adding `interaction_self_energy(U)` to `bead_potential(s, x)` assigns $v_{\mathrm{self}}$ to every
present bead on every slice. In `Canonical` runs, $v_{\mathrm{self}}$ cancels in fixed-$N$ move
acceptance ratios and adds $N v_{\mathrm{self}}$ to `ThermodynamicEnergy` and `CentroidVirialEnergy`.
In `GrandCanonical` runs, inserting or removing a worldline of $M$ beads shifts the log-weight by
$\mp\beta v_{\mathrm{self}}$, reproducing the exact grand-canonical weight $e^{\beta(\mu - v_{\mathrm{self}})N}$
for $N \in \{0, 1\}$.

**Validated by** `test/system/ewald.jl`: simple-cubic Wigner Madelung constant $\xi_{\mathrm{SC}}$
and NaCl Madelung constant $\alpha_{\mathrm{NaCl}}$ to $< 10^{-11}$; $\alpha$-invariance across
$\alpha L \in [1.5, 4.5]$ to $< 10^{-11}$; exact dipolar traceless tensor identity
$E(\hat{x}) + E(\hat{y}) + E(\hat{z}) = 0$ to $< 10^{-12}$ and direct spherical-shell lattice sum;
finite-$M$ PIMC agreement between `ThermodynamicEnergy` and `CentroidVirialEnergy` (Coulomb) and
between `canonical_moves` and `worm_moves` (hard-core dipolar); and exact analytic `GrandCanonical`
occupancy $\langle N \rangle$ and energy $\langle E \rangle$ for $N \in \{0, 1\}$.

---

## 31. Density imaginary-time correlation function (`DensityITCF`)

In a $d$-dimensional periodic box of side $L$ at inverse temperature $\beta = M \tau$, the Fourier density operator at reciprocal-lattice wavevector $\mathbf{q} = \frac{2\pi}{L}\mathbf{n}$ ($\mathbf{n} \in \mathbb{Z}^d$) is
$$\hat{\rho}_{\mathbf{q}} = \sum_{p=1}^{N} e^{-i \mathbf{q} \cdot \hat{\mathbf{r}}_p}.$$
The density imaginary-time correlation function (ITCF) is defined as
$$F(\mathbf{q}, t) = \frac{1}{\langle N \rangle} \left\langle \hat{\rho}_{\mathbf{q}}(t) \, \hat{\rho}_{-\mathbf{q}}(0) \right\rangle, \qquad \hat{\rho}_{\mathbf{q}}(t) = e^{t \hat{H}} \hat{\rho}_{\mathbf{q}} e^{-t \hat{H}}, \qquad t \in [0, \beta].$$
It is the two-sided Laplace transform of the dynamic structure factor $S(\mathbf{q}, \omega)$:
$$F(\mathbf{q}, t) = \int_{-\infty}^{\infty} e^{-t \omega} S(\mathbf{q}, \omega)\, d\omega.$$

### Discrete-time estimator, symmetry, and ratio normalisation

Because $\hat{\rho}_{\mathbf{q}}$ is diagonal in the coordinate basis, its expectation value at discrete imaginary-time lags $t = k\tau$ ($k = 0, 1, \dots, M - 1$) is measured directly in the closed ($Z$) sector from the per-slice Fourier density modes
$$\rho_j(\mathbf{q}) = \sum_{p=1}^{N} e^{-i \mathbf{q} \cdot \mathbf{r}_{p, j}}, \qquad j = 1, \dots, M.$$
Under `TakahashiImada`, bead coordinates are read at the shifted positions $\tilde{\mathbf{r}}_{p, j} = \mathbf{r}_{p, j} + \frac{\tau^2 \lambda}{6}\nabla V(\mathbf{r}_{p, j})$ via `observed_slice`.

Averaging over all $M$ starting slices $j$ exploits imaginary-time translation invariance:
$$A_k(\mathbf{q}) = \sum_{j=1}^{M} \operatorname{Re}\!\left[\rho_j(\mathbf{q}) \, \rho^*_{(j + k - 1) \bmod M + 1}(\mathbf{q})\right].$$
Since $\operatorname{Re}[\rho_j(\mathbf{q}) \rho^*_{j+k}(\mathbf{q})] = \operatorname{Re}[\rho_{j+k}(\mathbf{q}) \rho^*_j(\mathbf{q})]$, substituting $j' = (j + k - 1) \bmod M + 1$ shows that $A_{M - k}(\mathbf{q}) = A_k(\mathbf{q})$ holds identically sample by sample, reflecting $F(\mathbf{q}, \beta - t) = F(\mathbf{q}, t)$. Only the $\lfloor M/2 \rfloor + 1$ non-redundant lags $k = 0, 1, \dots, \lfloor M/2 \rfloor$ are stored.

For `MomentumShells`, $A_k(\mathbf{q})$ is averaged over all equivalent wavevectors in each shell of equal $|\mathbf{n}|$ (dividing by the shell multiplicity); for `MomentumGrid`, each wavevector in the cube $|n_a| \le n_{\max}$ is kept separately. Every point $(i, k)$ shares the single denominator $M N$ in `HistogramAccumulator`:
$$F(\mathbf{q}_i, k\tau) = \frac{\left\langle \frac{1}{\mathrm{mult}_i} \sum_{\mathbf{q} \in i} A_k(\mathbf{q}) \right\rangle}{\langle M N \rangle}.$$
In `Canonical` ($N$ fixed) this equals $\frac{1}{N M \cdot \mathrm{mult}_i} \sum_{\mathbf{q} \in i} \langle A_k(\mathbf{q}) \rangle$; in `GrandCanonical` ($N$ fluctuating, including $N = 0$ samples which add zero to both numerator and denominator) it gives the exact grand-canonical ratio $\frac{1}{\langle N \rangle} \langle \hat{\rho}_{\mathbf{q}}(k\tau) \hat{\rho}_{-\mathbf{q}}(0) \rangle$ with batch-means delta-method errors.

### Exact properties

1. **Static structure factor:** At $k = 0$ ($t = 0$), $F(\mathbf{q}, 0) = S(\mathbf{q}) = \frac{1}{\langle N \rangle} \langle |\hat{\rho}_{\mathbf{q}}|^2 \rangle$.
2. **Zero-momentum mode:** Since $\rho_j(\mathbf{0}) = N$, $F(\mathbf{0}, k\tau) = \langle N^2 \rangle / \langle N \rangle$ independently of $k$ (equal to $N$ in `Canonical`).
3. **$f$-sum rule:** Differentiating $F(\mathbf{q}, t)$ at $t = 0^+$ yields $-\partial_t F(\mathbf{q}, t)\big|_{t=0^+} = \frac{1}{2\langle N \rangle} \langle [\hat{\rho}_{\mathbf{q}}, [\hat{H}, \hat{\rho}_{-\mathbf{q}}]] \rangle = \lambda q^2$ for any velocity-independent potential. By convexity of $F(\mathbf{q}, t)$, the discrete-time finite-difference slope satisfies $-\frac{F(\mathbf{q}, \tau) - F(\mathbf{q}, 0)}{\tau} \le \lambda q^2$, approaching $\lambda q^2$ as $\tau \to 0$.

### Exact finite-$M$ analytical references on a $d$-torus

Because the free-particle torus propagator $\rho_0(\mathbf{r}, \mathbf{r}'; \tau)$ is exact for any finite Trotter step $\tau = \beta/M$, the discrete-time path integral reproduces the exact continuum ITCF for non-interacting particles at every $M$.

1. **Single free particle / $N$ distinguishable Boltzmannons:** In the plane-wave basis $|\mathbf{k}\rangle$ with $\mathbf{k} = \frac{2\pi}{L}\mathbf{n}$ and $E_{\mathbf{k}} = \lambda |\mathbf{k}|^2$, $\hat{\rho}_{-\mathbf{q}}|\mathbf{k}\rangle = |\mathbf{k} + \mathbf{q}\rangle$. For $s \in [0, \beta_{\mathrm{eff}}]$:
   $$F_1(\mathbf{q}, s; \beta_{\mathrm{eff}}) = \frac{\sum_{\mathbf{k}} e^{-(\beta_{\mathrm{eff}} - s) E_{\mathbf{k}} - s E_{\mathbf{k} + \mathbf{q}}}}{\sum_{\mathbf{k}} e^{-\beta_{\mathrm{eff}} E_{\mathbf{k}}}} = \prod_{a=1}^{d} \frac{\sum_{n \in \mathbb{Z}} e^{-(\beta_{\mathrm{eff}} - s) \lambda k_n^2 - s \lambda (k_n + q_a)^2}}{\sum_{n \in \mathbb{Z}} e^{-\beta_{\mathrm{eff}} \lambda k_n^2}}, \qquad k_n = \frac{2\pi n}{L}.$$
   For $N$ distinguishable non-interacting particles, cross terms $p \ne p'$ vanish for $\mathbf{q} \ne \mathbf{0}$ by translation invariance, so $F_{\mathrm{Boltz}}(\mathbf{q} \ne \mathbf{0}, t) = F_1(\mathbf{q}, t; \beta)$ and $F_{\mathrm{Boltz}}(\mathbf{q} \ne \mathbf{0}, 0) = 1$.

2. **Canonical $N$ ideal bosons:** In the permutation-cycle representation, beads on different cycles are independent and contribute zero for $\mathbf{q} \ne \mathbf{0}$. A cycle of length $\ell$ forms a single closed loop of inverse temperature $\ell\beta$ containing $\ell$ particles at imaginary times $r\beta$ ($r = 0, \dots, \ell - 1$). Summing over all $\ell^2$ particle pairs within a cycle of length $\ell$ and weighting by the canonical cycle-length distribution $\langle c_\ell \rangle = \frac{Z_1(\ell\beta) Z_{N-\ell}(\beta)}{\ell Z_N(\beta)}$ (with $Z_N(\beta)$ from Landsberg recursion) gives, for $\mathbf{q} \ne \mathbf{0}$:
   $$F_N(\mathbf{q}, t) = \frac{1}{N Z_N(\beta)} \sum_{\ell=1}^{N} Z_{N-\ell}(\beta) Z_1(\ell\beta) \sum_{r=0}^{\ell - 1} F_1(\mathbf{q}, r\beta + t; \ell\beta),$$
   with $F_N(\mathbf{q} \ne \mathbf{0}, 0) = S(\mathbf{q}) > 1$ (bosonic bunching).

3. **Grand-canonical ideal bosons (with capacity $C$):** Weighting canonical sectors by $W_N = e^{\beta \mu N} Z_N(\beta)$ gives
   $$F_{\mathrm{GC}, C}(\mathbf{q}, t) = \frac{\sum_{N=1}^{C} W_N \, N \, F_N(\mathbf{q}, t)}{\sum_{N=1}^{C} W_N \, N},$$
   which as $C \to \infty$ (for $\mu < 0$) sums identically to the Fock-space contraction formula $F_{\mathrm{GC}}(\mathbf{q} \ne \mathbf{0}, t) = \frac{1}{\langle N \rangle} \sum_{\mathbf{k}} e^{-t(E_{\mathbf{k} + \mathbf{q}} - E_{\mathbf{k}})} \bar{n}_{\mathbf{k}}(1 + \bar{n}_{\mathbf{k} + \mathbf{q}})$ with $\bar{n}_{\mathbf{k}} = (e^{\beta(E_{\mathbf{k}} - \mu)} - 1)^{-1}$.

**Validated by** `test/observables/density_itcf.jl`: exact finite-$M$ statistical agreement for 1D/2D/3D free Boltzmannons, 1D/2D/3D canonical ideal bosons (`MomentumShells` and `MomentumGrid`), grand-canonical worm ideal bosons, zero-allocation `observe!`, state I/O round-trip, and bit-level (`rtol = 1e-12`) agreement between `HostLoop()` and `KernelEx(CPU())` on interacting 2D `ContactInteraction` bosons.

## 32. Static structure factor (`StructureFactor`)

**Definition.** On one time slice of a configuration of N particles at positions rᵢ, the density
mode at the wavevector q = 2πn/L of the torus, n an integer vector, is ρ_q = Σᵢ e^{iq·rᵢ}.
The static structure factor and its connected part are

    S(q) = ⟨|ρ_q|²⟩/⟨N⟩ ,    S_c(q) = (⟨|ρ_q|²⟩ - |⟨ρ_q⟩|²)/⟨N⟩ ,

with the averages over the ensemble and over the M slices of the path. Every slice has the
distribution of the equal-time density operator, e^{-βH} read at one imaginary time, which a
cyclic shift of the beads maps onto any other, so the slice average has the expectation of one
slice and a smaller variance. In momentum space ρ_q = Σ_k a†_{k+q} a_k and S(q) is the Fourier transform of the
pair correlation: ⟨|ρ_q|²⟩ = ⟨N⟩ + ∫∫ ρ₂(r, r′) e^{iq·(r - r′)}. At q = 0, ρ_0 = N, so S(0) = ⟨N²⟩/⟨N⟩ and
S_c(0) = (⟨N²⟩ - ⟨N⟩²)/⟨N⟩, which is zero at fixed N and equals ⟨N⟩ κ_T/(βV) in the
grand-canonical ensemble (§12.8). In a state that keeps the translations
of the box, ⟨ρ_q⟩ = 0 for q ≠ 0 and S_c = S; in a lattice or a trap ⟨ρ_q⟩ is the Fourier
component of the density and S_c removes its Bragg peaks.

**Ratio of averages.** As in §12.9, the denominator depends on N, so the estimate is the ratio
of the two ensemble averages, not the average of the per-sample ratios. In the
grand-canonical ensemble a configuration then counts with its number of particles. At fixed N
the two agree. S_c is a function of four means, ⟨|ρ_q|²⟩, ⟨Re ρ_q⟩, ⟨Im ρ_q⟩ and ⟨N⟩, and the histogram of the observable (§16) holds them as ratios of block
sums, so the value and its error are the delete-one-block jackknife of that function. The
shell mean of S_c averages the function of the vectors of the shell, each with its own
⟨ρ_q⟩, as |⟨ρ_q⟩|² of the shell mean would not be the mean of the |⟨ρ_q⟩|².

**Cost.** For each slice the factors e^{2πi m x_a/L}, m = -nmax..nmax, of every coordinate
and particle are formed by powers of one exponential, as for the plane waves of the Green's
function (§12.7), and ρ_q is the sum over the particles of the product of the d factors of
the vector n: O(N d) per vector and slice, O(N M) per vector and sample, with no allocation. Since ρ_{-q} = conj(ρ_q) bit for bit, the vectors of a set that holds n and -n sum one of the two.
The plane waves have the period L of the box, so no image of a position needs choosing. Under
`TakahashiImada` the beads are read at the shifted positions of `Density`.

**Finite-M exactness.** The sampled weight of a slice is the weight of the path, and the
average of any function of one slice over it is exact at finite M whenever the weight is,
whatever M. This holds for the references of the tests:

- Ideal bosons: free links are sampled exactly, so the distribution of a slice is that of the
  density matrix of the ideal gas, and with the cycle expansion of §11 only the occupation
  numbers enter. For q ≠ 0, ⟨|ρ_q|²⟩ = N + Σ_k ⟨n_k n_{k+q}⟩ for a number state, since
  a†_{k+q} a_k a†_{k′-q} a_{k′} has diagonal part n_k n_{k+q} for k′ = k + q and n_{k+q} from the commutator.
  In the canonical ensemble of n particles the probability that the modes k and k′ hold at
  least m and m′ is x_k^m x_{k′}^{m′} Z_{n-m-m′}/Z_n with x_k = e^{-βλ(2πk/L)²} and Z_n the
  partition function of §11 (the generating function Π_k (1 - z x_k)^{-1} with z^m x_k^m the
  weight of m particles raised from the vacuum into k), so that
  n_k n_{k′} = Σ_{m,m′≥1} 1[n_k ≥ m] 1[n_{k′} ≥ m′] gives
  Σ_k ⟨n_k n_{k+q}⟩ = Σ_k Σ_{m,m′≥1} x_k^m x_{k+q}^{m′} Z_{n-m-m′}/Z_n, with Z_j = 0 for j < 0.
  In the grand-canonical ensemble restricted to N ≤ capacity the averages weigh the numbers n
  with P(n) ∝ e^{βμn} Z_n, as in §12.9, and S = Σₙ P(n) ⟨|ρ_q|²⟩ₙ/Σₙ P(n) n.
- One particle: |ρ_q|² = 1, so S = 1 exactly, and S_c = 1 - |⟨e^{iq·r}⟩|² with the bead density
  of the transfer matrix of the test helpers.
- Two hard points on a ring (the Tonks gas at N = 2): the exact pair propagator of §18 makes the
  slice distribution that of the continuum. With x = x₁ - x₂ ∈ (0, L) the eigenstates are
  e^{iKX} sin(πjx/L), K = 2πn/L, n + j + 1 even for bosons (`hard_rod_pair`), and
  |ρ_q|² = 2 + 2 cos(qx) depends on x alone. In the state j, ⟨cos(2πmx/L)⟩ = -δ_{jm}/2 for
  m ≥ 1, so S(2πm/L) = 1 - P(j = m)/2 with P(j) the thermal probability of the relative
  quantum number. Two hard points exchange without crossing, both advancing by about L/2,
  so the chain needs a permutation move: with only `Displace` and `Reshape` it stays in the
  sector of zero winding, whose statistics are the distinguishable ones (every n in the
  sum), which differ from the bosonic ones by 0.006 at the first two shells at β = 1, L = 3.

For more than two hard points, the continuum S(q) of free fermions at finite temperature is
not the finite-M value of the sampled weight, which contains the product of pair propagators:
no test uses it.

**Validated by** `test/observables/structure_factor.jl`: one particle in a periodic well, ideal
bosons canonical (N = 2, 3) and grand-canonical (μ = 0, -1, capacity 4), and two hard points,
each against the references above.

## 33. Exact finite-$M$ parameter derivatives

For a closed path-integral configuration $X$ with unnormalised weight
$W(X; \theta) = \exp(-S(X; \theta))$ and partition function $Z(\theta) = \sum_X W(X; \theta)$
(or grand-canonical $\Xi(\theta)$ with $-\beta \mu N$ in $S$), define the score function
$$D_\theta(X) = \frac{\partial S(X; \theta)}{\partial \theta} = -\frac{\partial \ln W(X; \theta)}{\partial \theta}.$$
Whenever the support of $W$ is independent of $\theta$ (or $W$ vanishes on any moving boundary),
differentiating $F(\theta) = -\beta^{-1} \ln Z(\theta)$ at fixed bead count $M$ gives
$$\frac{\partial F}{\partial \theta} = \frac{1}{\beta} \langle D_\theta \rangle.$$
For any ratio observable $R(\theta) = \langle A \rangle_\theta / \langle B \rangle_\theta = Z_A(\theta) / Z_B(\theta)$
(with $B \equiv 1$ for direct averages), the partition function cancels and
$$\frac{\partial R}{\partial \theta} = \frac{\langle \partial_\theta A - A D_\theta \rangle}{\langle B \rangle} - \frac{\langle A \rangle}{\langle B \rangle^2}\langle \partial_\theta B - B D_\theta \rangle,$$
which simplifies to $\langle \partial_\theta A \rangle - \mathrm{Cov}(A, D_\theta)$ when $B = 1$.

### Action and energy derivatives across factorisations

With slice weights $(c_j, d_j)$ equal to $(1, 0)$ for `Primitive`, $(1, 1/12)$ for
`TakahashiImada`, and `slice_weights(Chin, j)` for `Chin`, the potential and force action is
$$S_{\text{pot}} = \tau \sum_j c_j \sum_p V(x_{p,j}) + \tau^3 \lambda \sum_j d_j \sum_p |F_{p,j}|^2,$$
with $F_{p,j} = \nabla V(x_{p,j}) + \sum_{q \neq p} \nabla U(x_{p,j} - x_{q,j})$ when forces
are coupled and $F_{p,j} = \nabla V(x_{p,j})$ otherwise. Differentiating at fixed $M$ gives:
$$\partial_\theta S_{\text{pot}} = \tau \sum_j c_j \sum_p \partial_\theta V(x_{p,j}) + 2\tau^3 \lambda \sum_j d_j \sum_p F_{p,j} \cdot \partial_\theta F_{p,j},$$
$$\partial_\theta E_{\text{th}} = \frac{1}{M}\frac{\partial}{\partial \tau}(\partial_\theta S) = \frac{1}{M}\sum_j c_j \sum_p \partial_\theta V(x_{p,j}) + \frac{6\tau^2 \lambda}{M}\sum_j d_j \sum_p F_{p,j} \cdot \partial_\theta F_{p,j} - \frac{1}{M}\sum_{\text{links}} \frac{\partial^2 u_{\text{pair}}}{\partial \tau \partial \theta}.$$
For coupled pair forces, $\sum_p F_p \cdot \sum_{q \neq p} (\partial_\theta g_{pq})(x_p - x_q) = \sum_{p < q} (F_p - F_q) \cdot (x_p - x_q) \partial_\theta g_{pq}$.
For shifted-bead observables (`PairDistance` under `TakahashiImada` or `Chin`) with
$\tilde{x}_{p,j} = x_{p,j} + s_j F_{p,j}$ and $s_j = (2 d_j / c_j) \tau^2 \lambda$,
$$\partial_\theta |\tilde{x}_{p,j} - \tilde{x}_{q,j}|^2 = 2 s_j (\tilde{x}_{p,j} - \tilde{x}_{q,j}) \cdot (\partial_\theta F_{p,j} - \partial_\theta F_{q,j}).$$

### 1D Lieb-Liniger and 2D contact derivatives (Tan contact)

For `LiebLinigerInteraction(g)` (§18), $u = \ln F$ with $F = 1 - E Q = -\mathrm{expm1}(-a) + E(h + u_r q)$,
$w = \kappa\sqrt{\sigma}$, $\kappa = g/(4\lambda)$, $z = w + u_r$, $q = \sqrt{\pi}\mathrm{erfcx}(z)$,
$h = 1 - z q$, $q' = -2h$, and $h' = 2zh - q$. Since $\partial_\kappa Q = \sqrt{\sigma}(q - 2wh)$,
$$F_\kappa = -E\sqrt{\sigma}(q - 2wh), \qquad \frac{\partial u}{\partial g} = \frac{1}{4\lambda}\frac{F_\kappa}{F}.$$
Differentiating $F_\kappa$ with respect to $\sigma$ yields
$$F_{\kappa\sigma} = -E\sqrt{\sigma}\left[\frac{a + 1/2}{\sigma}(q - 2wh) + \frac{(u_r - 2w)h - w(w - u_r)h'}{\sigma}\right], \qquad \frac{\partial^2 u}{\partial \tau \partial g} = \frac{1}{2}\frac{F_{\kappa\sigma} F - F_\kappa F_\sigma}{F^2}.$$
For the virial pair-link term $v_{\text{vir}} = E w A / (2\tau F)$ with $A = q - 2w h$ and $\partial_w F = -E A$,
$$\frac{\partial v_{\text{vir}}}{\partial g} = \frac{\sqrt{\sigma}}{8\lambda\tau}\left[\frac{E(q - 6wh - 2w^2 h')}{F} + w\left(\frac{E A}{F}\right)^2\right].$$
The 1D Tan contact follows from $\partial F / \partial g = \lambda^2 \mathcal{C}_{1\text{D}}$.

### Virial, centroid-virial, and Ewald coupling derivatives

For `VirialEnergy` (§9, §17, §23) and `CentroidVirialEnergy` (§9.1, both full-cycle and windowed),
the link-image excess, cycle/window centroid displacements $\delta R_{p,j}$, and kinetic prefactor
depend only on the configuration $X$ and not on $\theta$. Thus $\partial_\theta E_{\text{vir}}$
and $\partial_\theta E_{\text{cvir}}$ differentiate only the potential, pair-virial, and
coupled-force terms at fixed $X$ and fixed $\delta R_{p,j}$, using $\partial_\theta V$,
$\partial_\theta \nabla V$, $\partial_\theta \nabla\nabla V$, and the corresponding pair
virial/gradient/Hessian derivatives. For `EwaldCoulomb(g)` and `EwaldDipolar(D)` (§30), the pair
energy, Madelung self-energy, and vector gradient scale linearly in $g$ or $D$ at fixed box size
and hard-core radius $r_{\text{core}}$ (the allowed domain $|r| \ge r_{\text{core}}$ does not move
with $D$, so no boundary term enters $\partial_D S$).

For `ContactPropagator` (§10), $t(k) = [(2/\pi)(\gamma + \ln(k/2) + \ln a)]^{-1}$ satisfies
$\partial t / \partial(\ln a) = -(2/\pi) t^2$. Differentiating the scattering correction $T(r_1, r_2; \sigma)$
under the integral sign gives $\partial T / \partial(\ln a)$ and $\partial^2 T / (\partial \sigma \partial \ln a)$,
tabulated alongside $R$ and $\partial R / \partial \sigma$. On a link with $F = 1 + R E$,
$$\frac{\partial u}{\partial \ln a} = \frac{R_a E}{F}, \qquad \frac{\partial^2 u}{\partial \tau \partial \ln a} = 2\lambda \frac{F_{a\sigma} F - F_a F_\sigma}{F^2},$$
with $F_a = R_a E$, $F_\sigma = (R_\sigma + R\,\mathrm{gap}/(4\sigma^2)) E$, and $F_{a\sigma} = (R_{a\sigma} + R_a\,\mathrm{gap}/(4\sigma^2)) E$.
The 2D Tan contact follows from $\partial F / \partial(\ln a) = (\lambda / (2\pi)) \mathcal{C}_{2\text{D}}$.
