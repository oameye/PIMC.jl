# 0038: The box must hold the image sum of a path over β

Status: accepted; amends the box bound of ADR 0022 and ADR 0035

## Context

The image sums of the torus propagator (`image_weight`, `image_moments`, `image_reach`, `draw_image`, ADR 0035) stop at 64 box lengths. Until now `System` checked that cut-off for one link only, (64 L)² ≥ 160 λτ. The moves evaluate the propagator and draw bridge images over segments of several links: `Reshape` and `Permute` over their windows, `OpenClose` over the gap of the worm, `Swap` over its window, and `initialise_paths!` over the closed loop of M links. `AdvanceRecede` grows free walks link by link, and the estimators sum images over single links. The windows and gaps are clamped to at most M - 1 links, so the longest segment is the initial loop, t = β, and the longest one inside an acceptance is (M - 1)τ.

Over a segment of m links the spread cL² = L²/4λmτ is m times smaller than for one link, and the images beyond 64 box lengths carry weight once cL² < 40/64². Every box between the two bounds then truncated the sum. At the old bound, L = 0.0699 for λ = 1/2 and τ = 1/4, the three-link segment of an M = 4 system has a log weight off by a relative 5.7·10⁻⁸ (2.6·10⁸ units in the last place) against the BigFloat image sum, and `draw_image` never proposes the images beyond 64, which carry a fraction of order exp(-64² cL²) of the weight. Both enter the acceptance of the move, so the chain was not exactly stationary in those boxes.

## Decision

`System` requires (64 L)² ≥ 160 λβ, that is L ≥ 0.198 √(λβ), about 1/18 of the thermal wavelength √(4πλβ), and throws an `ArgumentError` below it. Since no segment spans more than β, every image sum of an admitted system is complete to the stated tolerance, for every move and every window, with one check in one place and no cost in the Monte Carlo loop. The check replaces the single-link one, which it implies. The bound does not depend on M, so refining the time step never turns an admitted box into a refused one.

`test/system/torus_propagator.jl` ("every box System admits ...") scans boxes in steps of 2 % from far below the bound to well above it, and checks the propagator of every admitted one against the BigFloat image sum over every segment of 1 to M links. On the previous check it fails at 1.8·10⁻⁶ relative error; with this one it holds within 8 units in the last place.

Considered and not adopted:

- **A cut-off that grows with t**, the recurrence run until a term no longer changes the sum. It needs √(37/cL²) images, and its rounding grows with them (derivations §3). Measured against a BigFloat sum in one dimension, uncapped: 59 images, 91 ns and 2.9 ulp at cL² = 10⁻²; 185 images, 232 ns and 36 ulp at 10⁻³; 571 images, 634 ns and 268 ulp at 10⁻⁴; 1767 images, 1.45 µs and 2000 ulp at 10⁻⁵. The 8 ulp contract fails below cL² ≈ 10⁻³, the cost grows without bound, and the winding histogram, whose span is set by `image_reach`, grows with it. It would still need a bound at the boundary. The regime it opens, boxes far smaller than the thermal wavelength, is the one where the momentum (theta-function) form of ADR 0035 is the right evaluation, and no workload or thesis run is in it.
- **A bound per move at `thermalise!`/`measure!`**, (64 L)² ≥ 160 λ m τ with m the largest window or gap of the moves passed. It admits more boxes only for move sets without long windows, and only by up to a factor √M in L. It would couple every move type to the image cut-off, add a second check next to the one in `System`, and still leave the initial loop over β to cover. `Reshape` tunes its window during thermalisation, so its largest window is M - 1 in any case.
