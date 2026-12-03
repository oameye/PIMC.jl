# 0035: The image sum of a link follows from two exponentials

Status: accepted; the box bound that covers its cut-off is set by ADR 0038

## Context

Since ADR 0022 every segment weight is the torus propagator, ln Πₐ Σₙ exp(-(Δₐ + nL)²/4λt). Where the other images carry weight, the code evaluated two exponentials per image n and one logarithm per coordinate. `Permute` evaluates 4N such weights per attempt, so the image sum tripled its cost in small boxes (#53). The same image terms are summed by `image_moments` (energy and winding estimators), `spread_over_images!` (winding histogram) and `draw_image` (bridge proposals). Separately, `min_image` divided every coordinate difference by L (#39).

## Decision

- The images of a coordinate follow from the first pair by multiplication (`ImagePair`, `first_images`, `next_images`): image n + 1 has the weight of image n times exp(-cL(L ± 2Δ)) exp(-2ncL²), and exp(-2cL²) is the product of the first pair. That is two exponentials per coordinate, whatever the number of images, and every factor is at most one for |Δ| ≤ L/2. All four image sums use it.
- `torus_log_propagator` multiplies the factors 1 + w of its coordinates and takes one logarithm, none when every factor is one.
- `min_image` multiplies by `inv(L)`. Inside a loop over coordinates the compiler hoists the one division out of the loop, so no field or argument for 1/L is needed.
- `torus_log_propagator` is declared `public`, so that its agreement with a BigFloat image sum is tested through the public API (`test/system/torus_propagator.jl`), within 8 units in the last place from cL² = 0.01 to 10⁴.

Measured on Julia 1.13.4, base and candidate alternated in one session: `Permute` per attempt 2.11 → 1.61 µs (lattice N = 16, M = 100, L = 8), 0.69 → 0.47 µs (free N = 4, M = 16, L = 4), 0.86 → 0.54 µs (`images_N3_M4`). The chains and energies of every workload are bit-identical to before, over 400,000 steps of the image workloads, so the recorded reference runs stand.

Considered and not adopted:

- **The momentum (theta-function) form**, √(π/c)/L [1 + 2 Σₖ exp(-π²k²/cL²) cos(2πkΔ/L)], below a crossover in cL². Measured against the recurrence in two dimensions it costs 40 ns per weight at cL² = 0.01 and 0.1 against 126 and 72 ns, the same at cL² = 1, and more above (48 against 40 ns at π, 71 against 47 ns at 5). No workload reaches cL² below 5. It would add a second evaluation, a switching criterion and its error bound for a regime no run uses, and the image sums that need the individual images (`draw_image`, `spread_over_images!`) would keep the image form anyway.
- **One exponential per image pair**, exp(-cn²L²) 2cosh(2cnLΔ). `cosh` costs an exponential itself, so it saves less than the recurrence, which needs no exponential beyond the first pair.
- **Evaluating `Permute` weights only for candidates within reach.** Skipping a candidate is exact only when its weight underflows next to the largest, a log-weight gap beyond 745. In the boxes where the image sum costs anything, the gap is bounded by 2c·d(L/2)², 80 on the lattice workload and less on the others, so every candidate has weight and none can be skipped.
- **Storing 1/L in `System`** and passing it next to L. It would be a parallel argument of every geometry function, for a division that the hoisted `inv(L)` already removes from the loop.
