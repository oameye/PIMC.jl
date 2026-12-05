# 0054: GreensFunction resolves every momentum vector of a grid, MomentumGrid, as an alternative to shells

Status: accepted. Extends 0039, and averages the grid over the regrown worm ends of 0049 as
the shells do. `AbstractMomenta` is public since ADR 0061.

## Context

0039 averages G(k, gτ) over the shells of equal |n|. The shell mean is the right quantity for
an isotropic system, where it pools the vectors of a shell into one value with a smaller
error. It is not the quantity a lattice needs:

- **The momentum distribution of a lattice is anisotropic.** Its Bragg peaks at the reciprocal
  lattice vectors, the Wannier envelope that sets their heights, and the quasi-momentum
  structure inside the first Brillouin zone are images in k, and a time-of-flight experiment
  measures that image. The visibility of the interference pattern, the standard measure of
  phase coherence across the superfluid-insulator transition, compares n(k) at a Bragg peak
  with n(k) at a point of similar |k| in another direction, which a mean over the directions
  removes.
- **Shells mix inequivalent vectors even on a square lattice.** The lattices of
  `lattice_angles` have the symmetry of the square, and a shell is one orbit of it only while
  |n|² has one representation as a sum of two squares up to that symmetry. At |n|² = 25 the
  vectors (5, 0) and (4, 3) share a shell. In the box of four periods of the thesis lattice
  of norm 25, L = 20, the Bragg peaks sit at n = 4(a, b) with a + b even, since every
  difference of two beam vectors of norm 25 has an even sum of components: (4, 3) lies one
  step from the peak (4, 4), and (5, 0) lies between peaks, three steps from the nearest,
  (8, 0). A rectangular lattice, or a beam set of `OpticalLattice` without the square
  symmetry, separates (1, 0) from (0, 1) already.
- **The thesis computes these images.** arXiv:2406.03959 §3.5 shows the matter-wave
  interference patterns, the momentum distribution of the Integer Lattice Method lattices,
  with their reduction to the first Brillouin zone; its PIMC chapter measures the density and
  the superfluid fraction only. A PIMC n(k) of the interacting gas in the same lattices needs
  the resolved vectors.

The shell rows of 0039 are already a list of integer vectors with a row index per vector and a
multiplicity per row. A resolved set is that list with each vector its own row: the sample
loop, with the end regrowth of 0049, is unchanged, and only the construction and the axis of
`distribution` differ.

## Decision

- **The set of momenta is a type: `MomentumShells()` (the default) or `MomentumGrid()`.**
  `GreensFunction(s, moves, MomentumGrid(); nmax, regrowths)` resolves every vector of the
  cube |n_a| ≤ `nmax`, (2nmax + 1)^d rows; `GreensFunction(s, moves; nmax, regrowths)` takes
  the default `MomentumShells()`, the ball |n| ≤ `nmax` of 0039 and 0049, bit for bit. The two sets differ in
  behaviour, the enumeration of the rows and the meaning of the axis, so they are types
  (AGENTS.md: types for behaviour), dispatched on at construction. The closed supertype
  `AbstractMomenta` is internal, like `AbstractEnsemble`.
- **The set is the third positional argument, with a default; the cut-off is a keyword.**
  The package has both forms for a type with a default: `System` takes the interaction
  positionally (`interaction = NoInteraction()`) and the action and the ensemble as keywords.
  The rule applied here is the one that separates them: a positional argument says what the
  object is built from or resolves over, a keyword tunes it. The interaction is part of the
  Hamiltonian the system is; the action and the ensemble say how it is sampled. The set of
  momenta says what G is a function of, the shell |k| or the vector k, and with it the type of
  the observable and the meaning of every row of `distribution`. `nmax` tunes how far either
  set reaches and means the same for both, so it is a keyword (AGENTS.md: numbers that tune a
  call are keywords), as is `regrowths` of 0049. #127, open, builds `RegionDensityMatrix(s, moves, regions)` the same way,
  the regions being what that estimator resolves over; the decision does not rest on it. This
  is the form approved in the review of this change; the keyword form is weighed under Not
  adopted.
- **The type records the set; no field holds it.** `GreensFunction{S}` carries the set as a
  type parameter and no field of type `S`: after construction the rows, their multiplicities
  and the axis are the same data for both sets, and nothing reads a value of the set. The
  deletion test keeps the parameter. Without it the type of the observable would not say what
  the rows of its `distribution` are, and a caller that reads them would have to remember how
  it was built: the benchmark, which names the grid a scenario of its own next to the shells
  of the same workload, and user code that reshapes the grid into an image dispatch on it.
  The cost is a second compiled copy of `observe!` and `distribution` when both sets are used.
- **The names `MomentumShells` and `MomentumGrid`.** The prefix names the space. `Density` and
  the local `WindingSuperfluidFraction` already resolve a grid of real space, so a bare `Grid`
  would read as that one; for the same reason a bare `Shells` would read as the plural of the
  region `Shell` of real space that #127 proposes. `Grid` is the word `Density` uses.
- **The cube, not the ball.** The grid is an image: the cube gives a rectangular array and
  the shape of the `Density` grid. It is the cube 0039 already bounds by `largest_nmax(d)`
  (at most 10⁴ vectors), so the bound, the enumeration and the error of an out-of-range
  `nmax` are shared.
- **One output shape.** `distribution(G)` returns `(; axis = (k, t), mean, error)` with
  `mean` and `error` as rows × m̄ matrices for both sets. For the grid, `k` holds the 2nmax + 1
  values 2πm/L of one component, the same along every axis, and the rows are the vectors in
  column-major order, first component fastest: the convention of `Density`, whose axis is one
  coordinate repeated d times. `reshape(mean, ntuple(_ -> length(k), d)..., :)` is the image
  at every time. The axis is a `Vector{Float64}` for both sets, so `distribution`
  returns one type whatever the type parameter.
- **One end regrowth for both sets.** The candidates of 0049, their weights and the factorised
  sum Re[(Σᵢ aᵢ e^{ik·xᵢ})(Σⱼ bⱼ e^{ik·yⱼ})*] are computed per vector and added to the row of
  that vector, so one implementation (`EndCandidates`, `regrow_ends!` and the plane-wave
  tables) fills the rows of either set. With the default `regrowths = 4` a grid at
  `nmax > 0` draws its candidates from the generator of the system, as the shells do, so a
  chain that measures it differs in its random numbers from one that does not. With
  `regrowths = 0` it reads the stored ends: its centre then equals the `nmax = 0` value to
  the bit, and its means over a shell equal the shell rows of the stored ends to rounding.
  With regrowths the centre agrees with the `nmax = 0` value to 10⁻¹² relative, and the
  shell means agree with regrown shells only statistically, since each observable draws its
  own candidates.
- **Both halves of the grid.** The estimator cos(k·(h - t)), and its average over the
  candidates, is even in k sample by sample, so the image is symmetric under n → -n.
  Keeping both halves doubles memory and the products per sample, but gives the image
  without a reconstruction step for the caller; at `nmax = 10` in two dimensions it is 441
  rows, 225 kB per gap.
- **Cost.** Per open sample at `nmax > 0` the grid takes, per vector of the cube, one product
  over the axes per candidate for the head and one for the tail, (2nmax + 1)^d vectors ×
  (`regrowths` + 1) candidates × 2 ends, and one histogram addition. The shells take the
  same products per vector of the ball and one addition per shell. At every number of
  candidates the grid takes as many products as the shells in one dimension, and at large
  `nmax` about 4/π times as many in two and 6/π in three (25/13 at `nmax = 2` in two).
  The draws and weights of the candidates and their plane-wave tables, one complex
  exponential per axis and candidate and `nmax` products for the other harmonics, do not
  depend on the set. Memory is 512 bytes per row and gap; the `HistogramAccumulator` limit
  of 10⁶ points allows m̄ up to 102 at the largest grid of two dimensions, and beyond it the
  constructor throws an `ArgumentError` that names `nmax` and m̄.

## Not adopted

- **User-given vectors.** A list of integer vectors as a keyword covers line cuts along
  high-symmetry paths at less cost. It needs a second input that must be validated against
  the dimension and the cube bound, and an axis that is the list itself, a d × rows matrix,
  so `distribution` would return a different axis type than for shells. A cut is a slice of
  the grid, and the grid of the lattices at hand (L of a few periods, nmax below 49) fits the
  memory bound.
- **Shells by the symmetry orbits of the potential.** It would pool the equivalent vectors of
  a lattice and keep the error of shells, but needs the point group of every potential as
  part of the potential interface, and a test of it for user potentials. The grid holds every
  orbit, and the caller averages the rows of one orbit.
- **Replacing shells by the grid.** For an isotropic system the shell mean is the quantity of
  interest, with the error of the pooled vectors and its covariance; averaging grid rows
  afterwards gives the mean but not its error.
- **A separate observable** such as `MomentumDistribution`. It would be a second
  implementation of the same estimator over the same sample loop, which 0039 rejected for
  the gap of one link for the same reason.
- **A keyword `momenta` with a scoped enum `Momenta.Shells` or `Momenta.Grid`.** The two
  values select different code, the enumeration and the axis, through a runtime branch, which
  AGENTS.md reserves for types ("enums for finite semantic state, types for behaviour"); a
  type also dispatches at compile time and extends without a new branch in every function
  that reads the mode.
- **The type as a keyword, `momenta = MomentumGrid()`**, as `System` takes
  `action = TakahashiImada()` and `ensemble = GrandCanonical()`. Every option of the observables
  on main is a keyword today, and the set would sit next to its cut-off. Both forms are
  resolved at compile time (a keyword call specialises on the type of its named tuple), so
  neither speed, inference nor trimming decides between them. Not adopted, because the set
  decides what G is a function of and the type of the observable, as the interaction does
  for `System`, rather than tuning one quantity, and because the positional form is the
  approved one. Construction is uniform across the G-sector estimators: if #127 merges with
  its regions as a keyword, both move to the keyword form in one change.
- **No type parameter.** Rows, multiplicities and axis are the same data for both sets, so
  `observe!` would be compiled once. Not adopted: the type would no longer say what the rows
  of `distribution` are (Decision).
- **A `Bool` keyword.** A flag names neither set and is a runtime branch, as the enum.
