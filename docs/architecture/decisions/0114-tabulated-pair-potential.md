# 0114: TabulatedPairPotential and LAMMPS table reader

Status: accepted

## Context

Users simulating realistic quantum fluids (e.g. para-hydrogen, neon, ab initio 4He potentials
beyond HFDHE2, dipolar or Rydberg-dressed atoms, or ML-fitted pair potentials) commonly have
an isotropic pair potential V(r) given on a radial grid `(r, U)` or in a standard LAMMPS
`pair_style table` file rather than as a closed-form analytic expression. Previously, using a
new pair potential in PIMC.jl required writing a custom `AbstractPairPotential` subtype with
hand-derived analytic `pair_potential_derivative` and `pair_potential_second_derivative`
methods to unlock `CutoffMode.ShiftedForce`, `VirialEnergy`, `CentroidVirialEnergy`, and
`TakahashiImada`.

A built-in `TabulatedPairPotential` needs to:
- Support both uniform and non-uniform radial grids without `Union` types or runtime dispatch.
- Provide mutually consistent C2 values, first derivatives, and second derivatives, plus a
  fused value-and-derivative evaluation on the hot path with zero allocations.
- Adapt seamlessly to GPU backends under `KernelEx` and `CheckerboardEx`.
- Parse standard LAMMPS `pair_style table` files using pure Julia Base (zero extra
  dependencies, trim-safe under `juliac --trim=safe`).

## Decision

1. **Export `TabulatedPairPotential{V <: AbstractVector{Float64}} <: AbstractPairPotential`.**
   - Constructed via `TabulatedPairPotential(r, u; core = 0.0)`, validating at the boundary
     that `length(r) == length(u) >= 4`, `0 <= r[1] < r[2] < ... < r[end]`, all entries are
     finite, and `0 <= core < r[end]` (throwing `ArgumentError` otherwise).
   - Precomputes C2 not-a-knot cubic spline coefficients `(a, b, c, d)` on each interval
     `[r[i], r[i+1]]` by solving the strictly diagonally dominant `(n - 2) x (n - 2)` interior
     tridiagonal system with an unpivoted O(n) Thomas sweep. Not-a-knot boundary conditions
     reproduce cubic polynomials exactly and avoid the O(h^2) endpoint curvature error that
     natural splines (`S''(rmin) = 0`) incur on steep repulsive cores.
   - Uniform vs non-uniform grid lookup is encoded by a single concrete `inv_dr::Float64` field
     (zero `Union` types): when the grid is uniform within `1e-10 * dr`, `inv_dr = inv(dr) > 0`
     selects O(1) index arithmetic; otherwise `inv_dr = 0.0` selects O(log n) binary search.
   - Implements the full `AbstractPairPotential` contract:
     `pair_potential`, `pair_potential_derivative` (`has_gradient = true`),
     `pair_potential_second_derivative` (`has_hessian = true`), fused
     `pair_potential_and_derivative` (single interval lookup), and `core_radius`.
   - Below `rmin`, evaluates C1 linear extrapolation `V(rmin) + V'(rmin) * (r - rmin)` (with
     `V'' = 0`) so a repulsive inner wall cannot bend downward under cubic extrapolation.
     Strictly above `rmax`, returns `0.0` for value and derivatives (while `r == rmax`
     evaluates the right spline endpoint so `CutoffMode.ShiftedForce` at `rmax = V.rmax`
     reads exact endpoint values).

2. **Register GPU adaptation in `PIMCKernelAbstractionsExt`.**
   - Register `Adapt.@adapt_structure TabulatedPairPotential` and
     `Adapt.@adapt_structure PrimitivePairInteraction` (with a 5-argument inner constructor on
     `PrimitivePairInteraction` that performs no scalar indexing) so
     `PrimitivePairInteraction(TabulatedPairPotential(...))` adapts cleanly to GPU arrays under
     `KernelEx` and `CheckerboardEx`.

3. **Export `read_lammps_table(io_or_path; section = "", core = 0.0)`.**
   - Implemented in pure Base with concrete methods on `IO` and `AbstractString` (no `Union`
     types, no external dependencies, trim-safe).
   - Parses standard LAMMPS `pair_style table` sections (`N <n>`, optional `R`, `RSQ`,
     `FPRIME`, `EQ`, `BITMAP` header keywords, and `n` rows of `idx r energy force`), skipping
     blank lines and `#` comments, selecting the first section when `section == ""` or the
     matching named section otherwise, and throwing `ArgumentError` on missing or malformed
     input.
   - Builds the C2 spline from the `(r, energy)` columns so that `pair_potential`,
     `pair_potential_derivative`, and `pair_potential_second_derivative` are mutually exact
     derivatives of one potential (avoiding any inconsistency between tabulated energy and
     tabulated force columns in virial estimators).

## Considered and not adopted

- **Natural cubic spline (`S''(rmin) = S''(rmax) = 0`).** For steep repulsive potentials such
  as Aziz HFDHE2, `V''(rmin)` is large and positive; forcing `S''(rmin) = 0` introduces
  unnecessary O(h^2) error near the inner boundary. Not-a-knot preserves a strictly diagonally
  dominant tridiagonal system while remaining O(h^4) in `V`, O(h^3) in `V'`, and O(h^2) in
  `V''` up to the endpoints.
- **Cubic Hermite interpolation using the LAMMPS `force` column directly.** A C1 Hermite
  spline has discontinuous `V''(r)` at every knot, which degrades `TakahashiImada` virial
  estimators, and any slight numerical discrepancy between a user's `energy` and `force`
  columns would break exact consistency. Building the C2 spline from `(r, energy)` guarantees
  consistent `V`, `V'`, and `V''` everywhere.
- **Separate types for uniform vs non-uniform grids.** Two distinct types would double
  specialization across `System`, moves, observables, and GPU kernels for no measurable gain,
  since the `inv_dr > 0.0` branch is statically predicted on every call.
- **External spline or parsing dependencies.** Adding `Interpolations.jl` or `DataInterpolations.jl`
  would increase load time, binary size, and trim surface for a 50-line Thomas solver.

## Consequences

- `TabulatedPairPotential` sampled from `AzizPotential()` (601 points on `[0, 6]` A, uniform
  or non-uniform) reproduces `AzizPotential()` on `[1.5, 5.95]` A to `3.3e-7` relative error
  in `V`, `5.3e-5` in `V'`, and `1.1e-2` in `V''` (limited only by the C1 damping cusp of
  `AzizPotential` at `x = D`), and matches `AzizPotential()` finite-M `ThermodynamicEnergy`
  and `CentroidVirialEnergy` within statistical error under both `Primitive` and
  `TakahashiImada`, as well as under `PairPotentialInteraction`, `KernelEx(CPU())`, and
  `CheckerboardEx(CPU())`.
- `PrimitivePairInteraction(TabulatedPairPotential(...); cutoff = CutoffMode.ShiftedForce)`
  is included in `INTERACTIONS` (`workloads/workloads.jl`), covering it automatically in
  `test/system/interface.jl`, `test/quality/allocations.jl`, `test/quality/inference.jl`, and
  `test/trim/public_calls.jl`.
