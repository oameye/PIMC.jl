# 0115: Long-Range 3D Ewald Interactions (`EwaldCoulombInteraction` and `EwaldDipolarInteraction`)

Status: accepted

Implements `#146` (Y7): long-range three-dimensional Coulomb and aligned dipolar pair interactions in a periodic cubic box using Ewald summation.

## Context

`PIMC.jl` previously supported short-range and isotropic pair potentials whose pair action depends only on the scalar squared separation `rr = |r|^2`. Long-range $1/r$ (3D Coulomb bosons with a neutralizing background) and $1/r^3$ (3D aligned dipolar bosons) interactions in a periodic cubic box of side $L$ cannot be truncated at $L/2$ without severe finite-size bias and cannot be expressed purely as a function of $|r|^2$:

1. **Cubic periodic anisotropy:** Even for the isotropic bare $1/r$ Coulomb potential, the periodic Ewald sum $V_{\text{Ewald}}^{\text{Coulomb}}(\mathbf{r})$ depends on the 3D minimum-image displacement vector $(\Delta x, \Delta y, \Delta z)$ near the box faces. Aligned 3D dipoles are inherently anisotropic at every separation.
2. **Per-particle self-energy:** Periodic Ewald summation for $N$ unit charges with a uniform neutralizing background separates cleanly into $\sum_{p<q} V_{\text{Ewald}}^{\text{Coulomb}}(\mathbf{r}_p - \mathbf{r}_q) + N v_{\text{self}}$, where $v_{\text{self}} = \frac{g}{2}\xi_{\text{SC}}/L$ ($\xi_{\text{SC}} \approx -2.83729747948062$). Both total energy estimators and `GrandCanonical` insertion/removal weights must include $N v_{\text{self}}$ consistently.
3. **Pure-Base hot path and GPU compatibility:** The hot path must remain allocation-free, concretely typed, trimmable under `juliac --trim=safe`, and adaptable to GPU backends via `Adapt.@adapt_structure` without calling `SpecialFunctions` at evaluation time.

## Decision

### 1. Specification and prepared types (`src/ewald.jl`)

- **`EwaldCoulombInteraction(g; α = 0.0, tol = 1e-12)`** prepares into **`EwaldCoulomb{V <: AbstractVector{Float64}}`** via five-argument `prepare_interaction(U, dim, τ, λ, L)`.
- **`EwaldDipolarInteraction(D; axis = (0.0, 0.0, 1.0), rcore = 0.0, α = 0.0, tol = 1e-12)`** prepares into **`EwaldDipolar{V <: AbstractVector{Float64}}`** with spherical-shell (vacuum) boundary conditions (`+4πD/(3L^3)` surface term), so the dipole tensor is exactly traceless ($V(\mathbf{r}; \hat{x}) + V(\mathbf{r}; \hat{y}) + V(\mathbf{r}; \hat{z}) = 0$), its spatial average over the box vanishes, and the simple-cubic self-energy vanishes identically. Because bare 3D dipoles are head-to-tail attractive ($-2D/r^3 \to -\infty$), an optional hard-core radius `rcore > 0` stabilizes PIMC simulations.
- Both prepared structs store precomputed half-sphere reciprocal vectors `(kx, ky, kz, wk)` (exploiting $\mathbf{k} \leftrightarrow -\mathbf{k}$ symmetry), real-space cutoff `rcut2`, image bound `nmax`, and exact constant `v_self`. They are independent of `τ` and `λ`, so one prepared table can be shared across temperatures in `Tempering`, `TemperingBatch`, and `Replicas`.
- Real-space $\operatorname{erfc}(\alpha R)$ and $e^{-\alpha^2 R^2}$ are evaluated from the existing pure-Base Chebyshev/asymptotic `scaled_erfcx` and `reflection_terms` in `src/interactions.jl` (accurate to $1.1 \times 10^{-15}$ relative, trim-safe, and GPU-compatible).
- Both `bead_term_vec` and `pair_value_and_gradient_vec` canonicalize $(\Delta x, \Delta y, \Delta z)$ to the lexicographically non-negative half-space before summing real- and reciprocal-space terms, guaranteeing bit-identical symmetry $V(\mathbf{r}) \equiv V(-\mathbf{r})$ and $\nabla V(\mathbf{r}) \equiv -\nabla V(-\mathbf{r})$ for the pair-action cache invariant in `check_invariants`.

### 2. Minimal extension of the `AbstractInteraction` interface (`src/interactions.jl`)

- Five-argument `prepare_interaction(U, dim, τ, λ, L)` defaults to four-argument `prepare_interaction(U, dim, τ, λ)`, preserving full compatibility for all box-independent interactions.
- Compile-time traits with zero-cost defaults for existing isotropic interactions:
  - `is_anisotropic(::AbstractInteraction) = false` together with `bead_term_vec(U, dx, dy, dz)`
  - `has_vector_gradient(::AbstractInteraction) = false` together with fused `pair_value_and_gradient_vec(U, dx, dy, dz) -> (V, gx, gy, gz)` for `CentroidVirialEnergy` (declared `true` for `EwaldCoulomb` and for `EwaldDipolar` when `rcore == 0.0`; rejected when `rcore > 0.0` because a hard wall carries a boundary virial impulse)
  - `interaction_self_energy(::AbstractInteraction) = 0.0`, added once in `bead_potential(s, x)` (and in `centroid_virial_energy`), so `Canonical` energy estimators, `GrandCanonical` worm insertion/removal/advance/recede moves, `Tempering`, `Replicas`, and `check_invariants` automatically include $N v_{\text{self}}$ with zero overhead for interactions with `v_self == 0`.
- `ScaledInteraction` forwards all new traits and methods.
- `Adapt.@adapt_structure PIMC.EwaldCoulomb` and `Adapt.@adapt_structure PIMC.EwaldDipolar` enable GPU `KernelEx` execution.

## Alternatives not adopted

- **Computing $k$-space structure factors $\left|\sum_p e^{i\mathbf{k}\cdot\mathbf{r}_p}\right|^2$ via a separate global slice cache:** Would introduce a second mutable slice cache parallel to `s.pairs` and require custom incremental updates in every move (`Displace`, `Reshape`, `Permute`, `OpenClose`, `AdvanceRecede`, `Swap`). Treating $V_{\text{Ewald}}(\mathbf{r}_p - \mathbf{r}_q)$ as an exact periodic pair potential with `has_bead_terms(U) = true` integrates cleanly with every existing move, pair cache, observable, and `KernelEx` workgroup kernel with zero duplicated state.
- **Tin-foil (conducting) dipolar boundary conditions without the $+4\pi D/(3L^3)$ term:** Leaves a non-zero trace $E(\hat{x}) + E(\hat{y}) + E(\hat{z}) = -2\pi D N^2 / L^3$ and a non-zero simple-cubic self-energy $-2\pi D / (3L^3)$, whereas spherical-shell (vacuum) boundary conditions match the direct spherical-shell lattice sum of physical magnetic/electric dipoles in vacuum and satisfy the exact traceless tensor identity.
- **Calling `SpecialFunctions.erfc` on the hot path:** Violates the pure-Base hot-path rule for trimming and GPU kernels; the existing `scaled_erfcx` + `reflection_terms` pair matches `SpecialFunctions.erfc` to $\le 3 \times 10^{-17}$.

## Consequences

- 3D Coulomb and aligned dipolar bosons can now be simulated in `Canonical` and `GrandCanonical` ensembles with exact periodic Ewald summation, exact Madelung self-energy, and `CentroidVirialEnergy` (for smooth Coulomb and unregularized dipoles).
- Existing isotropic interactions incur zero runtime or allocation overhead and remain bit-identical on all recorded golden chains.
