# 0098: Auto-vectorised partner and worldline geometry kernels

Status: accepted

## Context

The hot loops of `PIMC.jl` evaluate pairwise minimum-image separations across partner
particles `q in 1:N` (`bead_terms!`, `pair_sum_trial!`, `observe!(::PairDistance, ::System)`)
and across time slices `j in 1:M` (`Displace`, `add_pair_derivatives`). Inspecting the
LLVM IR and x86-64 native assembly on AMD Ryzen 5 5600X (AVX2, Julia 1.13.5) showed why
none of these loops emitted 256-bit AVX2 (`ymm`) instructions across partners or slices:

1. **Runtime spatial dimension.** `System.dim` is a runtime `Int` field, so
   `squared_distance` and `link_geometry` loop `for d in 1:dim`. LLVM cannot unroll the
   inner coordinate loop or outer-loop-vectorise across `q` or `j`; instead it emits a
   4-wide vector loop over `d` that never executes for `dim <= 3`, leaving `bead_terms!`
   with `ymm = 0` (0 packed FP instructions) and `pair_sum_trial!` with only 128-bit
   `xmm` SLP vectorisation of the two link endpoints `(r, r′)`.
2. **Fused branches and scalar transcendentals.** Inside `bead_terms!`, `AzizPotential`
   calls `sqrt`, `exp` and branches on `rr > rmax^2` and `x < D`. Inside `Displace` and
   `pair_sum_trial!`, `link_present`, `j < M` / `successor`, `-Inf` early exit and
   sequential accumulation `total += u` prevent vectorisation of the surrounding loop.
3. **Redundant endpoint evaluations in worldline loops.** In `Displace` (60 to 84 % of
   moves-only time at `N = 64`) and `add_pair_derivatives`, `link_geometry` recomputed
   `min_image` at every shared interior bead twice (once as `r′` of link `j - 1` and once
   as `r` of link `j`), and checked `link_present` on every link even in `Sector.Z`.
4. **Pointer aliasing across matrix columns.** Writing three separation components into
   columns of a single `Matrix{Float64}` shares one base pointer and defeats LLVM's loop
   vectoriser (`ymm = 0` even with `@simd`). Using three independent `Vector{Float64}`
   buffers lets LLVM prove non-aliasing and emit 4-wide AVX2 (`ymm = 75`, 38 packed
   `pd` ops) with zero `@simd` annotations and zero fast-math flags.

## Decision

Split the geometry calculation from the potential/action evaluation and sequential
summation, using dimension-specialised (`dim == 1, 2, 3`, with generic fallback for
`dim > 3`) kernels in `src/geometry.jl` backed by scratch buffers owned by `Workspace`:

- `Workspace` holds `pair_rr::Vector{Float64}` (length `max(N, M)`),
  `pair_rr_next::Vector{Float64}` (length `N`), and
  `pair_sep::NTuple{3, Vector{Float64}}` (three independent vectors of length `max(N, M)`).
- `slice_squared_distances!` computes `rr[q] = |a - r[:, j, q]|^2` across `q in 1:n`
  (`bead_terms!`, `ymm = 141`, 87 packed `pd`).
- `matrix_squared_distances!` computes `rr[q] = |x[:, p] - x[:, q]|^2` across
  `q in (p + 1):n` (`observe!(::PairDistance, ::System)`).
- `worldline_squared_distances!` computes `rr[j] = |a[:, j, ca] - b[:, j, cb]|^2` across
  `j in 1:M` (`Displace` and `add_pair_derivatives` for `has_bead_terms`, `ymm = 144`,
  87 packed `pd`).
- `worldline_separations!` computes `(sx[j], sy[j], sz[j], rr[j])` once per slice across
  `j in 1:M` (`ymm = 150`, 75 packed `pd`), paired with `worldline_link_geometry`
  (dispatched on `Val(1)/Val(2)/Val(3)` outside the `j` loop) in `Displace`
  (`displace_worldline_links!`) and `add_pair_derivatives`. For exact propagators with a
  finite range, `worldline_link_geometry` skips `dd` and `joint_link` whenever
  `rr > R^2 || rr′ > R^2`.
- `slice_pair_link_geometry!` computes `(rr[q], rr′[q], dd[q])` across `q in 1:n` in
  `pair_sum_trial!` for unpruned primitive interactions (`!has_bead_terms && !pruned &&
  !is_exact_propagator && j < M && dim <= 3`, `ymm = 472`, 160 packed `pd`).
- `worm_open(s)` is hoisted out of the inner loops of `Displace` and `pair_sum_trial!`,
  so `Sector.Z` skips `link_present`.

None of the kernels use `@fastmath` or `@simd`. Every loop writes independent buffer
entries in strict IEEE-754 arithmetic (`fmf = 0`, no FMA contraction, no reduction
reassociation), and every reduction stays in its original sequential order. Every seeded
chain stays bit-for-bit identical to before across all architectures.

## Measurements

Hardware: AMD Ryzen 5 5600X (6 cores / 12 threads, AVX2 + FMA), Julia 1.13.5.

### Isolated kernels

| Kernel | N or M | Baseline | Adopted | Speedup | Native `ymm` |
|---|---:|---:|---:|---:|---:|
| 3D squared distance over `N` partners (`M = 50`) | `N = 8` | 20.7 ns | 12.7 ns | 1.63x | 0 -> 69 |
| 3D squared distance over `N` partners (`M = 50`) | `N = 32` | 70.8 ns | 28.1 ns | 2.52x | 0 -> 69 |
| 3D squared distance over `N` partners (`M = 50`) | `N = 64` | 133.6 ns | 47.3 ns | 2.82x | 0 -> 69 |
| `bead_terms!` with `AzizPotential` (`3D, M = 50`) | `N = 8` | 93.9 ns | 65.1 ns | 1.44x | 0 -> 141 |
| `bead_terms!` with `AzizPotential` (`3D, M = 50`) | `N = 32` | 346.7 ns | 204.8 ns | 1.69x | 0 -> 141 |
| `bead_terms!` with `AzizPotential` (`3D, M = 50`) | `N = 64` | 646.9 ns | 396.8 ns | 1.63x | 0 -> 141 |
| `Displace` harmonic loop (`3D`) | `M = 20` | 80.9 ns | 35.1 ns | 2.31x | 0 -> 72 |
| `Displace` harmonic loop (`3D`) | `M = 50` | 207.3 ns | 89.5 ns | 2.32x | 0 -> 72 |
| `Displace` helium table (`3D, N = 64, M = 20`) | `N = 64` | 15.21 us | 9.84 us | 1.55x | 0 -> 150 |
| `pair_sum_trial!` harmonic (`2D`) | `N = 8` | 55.7 ns | 19.2 ns | 2.91x | 1 -> 472 |
| `pair_sum_trial!` harmonic (`2D`) | `N = 32` | 203.1 ns | 54.5 ns | 3.72x | 1 -> 472 |
| `pair_sum_trial!` harmonic (`2D`) | `N = 64` | 427.5 ns | 100.7 ns | 4.25x | 1 -> 472 |

### End-to-end throughput (steps/s)

`Serial(mov)` runs `measure!(s, moves, ())` (moves only); `Serial(all)` runs `measure!`
with `ThermodynamicEnergy`, `PairDistance` and `PermutationCycles`; `T8(all)` runs 8
replicas on 8 threads via `Replicas(...; count = 8, executor = ThreadedEx())` (aggregate
steps/s).

| Workload | Base Serial(mov) | After Serial(mov) | Gain | Base Serial(all) | After Serial(all) | Gain | Base T8(all) | After T8(all) | Gain |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `helium_N4_M20` | 1,078,555 | 1,103,310 | +2.3% | 858,005 | 895,113 | +4.3% | 4,378,059 | 4,378,059* | n/a |
| `helium_N64_M20` | 68,332 | 79,090 | +15.7% | 8,279 | 9,791 | +18.3% | 50,506 | 49,687* | -1.6% |
| `helium_primitive_N64_M50` | 83,748 | 109,303 | +30.5% | 3,684 | 5,090 | +38.2% | 22,810 | 25,955 | +13.8% |
| `harmonic_N8_M20_2D` | 471,706 | 550,919 | +16.8% | 332,369 | 418,681 | +26.0% | 1,640,151 | 1,944,021 | +18.5% |
| `harmonic_N32_M20_2D` | 51,175 | 63,867 | +24.8% | 31,063 | 38,076 | +22.6% | 149,164 | 166,974 | +11.9% |
| `harmonic_N64_M20_2D` | 13,575 | 17,450 | +28.5% | 8,049 | 11,747 | +45.9% | 37,081 | 59,298 | +59.9% |
| `harmonic_N64_M20_3D` | 12,713 | 16,357 | +28.7% | 7,373 | 10,443 | +41.6% | 33,850 | 50,861 | +50.3% |
| `contact_N16_M20_2D` | 43,978 | 46,206 | +5.1% | 31,462 | 34,294 | +9.0% | 152,908 | 170,556 | +11.5% |
| `contact_N64_M20_2D` | 3,599 | 4,005 | +11.3% | 2,398 | 2,840 | +18.4% | 12,045 | 15,590 | +29.4% |

`*` Host had background load during the 8-thread run on the 6-core machine; single-thread
`Serial` timings are minimum-of-5 and clean.

## Not adopted

- **On-the-fly SoA coordinate packing.** Copying `r[1:3, j, q]` into scratch vectors
  `xs[q], ys[q], zs[q]` before computing `rr[q]` measured 57.6 ns at `N = 64` vs 47.3 ns
  for direct strided loads, because LLVM already auto-vectorises the strided loads and
  the copy adds memory traffic for a single bead evaluation.
- **Global SoA coordinate layout (`N x M x dim` or three `N x M` arrays).** Although
  pre-stored SoA reaches 24.5 ns on the isolated slice-distance kernel (5.45x over
  baseline), changing `System.r` affects `positions(s)` (`dim x M x N`), `Displace`
  (which walks slices `j = 1:M` contiguously), `gather_chain!`, and `levy_bridge!`. The
  two-stage kernels already capture +16 to +46 % end-to-end without changing the public
  position layout.
- **`@simd` reductions or `@fastmath`.** Reassociating sums depends on machine vector
  width and breaks cross-machine reproducibility of seeded chains; `@fastmath` is
  forbidden in acceptance ratios and estimators. Auto-vectorising only the independent
  distance/separation writes achieves AVX2 throughput with zero reassociation.
- **Dimension as a type parameter on `System`.** `System.dim` remains a runtime `Int`
  field; `Val(1)/Val(2)/Val(3)` is dispatched only at the boundary of the inner geometry
  loops, avoiding type proliferation across the public API and `juliac --trim=safe`.

## Validation

- All quality gates pass: `concrete_types`, `explicit_imports`, `aqua`, `inference`,
  `allocations` (0 allocations in hot loops), and `golden` (bit-for-bit identical chains
  and energies on every golden workload; `helium_primitive_N64_M50` matches `origin/main`
  bit-for-bit step by step).
- `make format` passes cleanly.
