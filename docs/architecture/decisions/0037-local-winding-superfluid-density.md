# 0037: The local superfluid density of the periodic box is the profile of `WindingSuperfluidFraction`

Status: accepted

## Context

The global winding fraction ρ_s/ρ = L²⟨W²⟩/(2dλβN) (derivations §14) says how much of a system in a periodic box is superfluid, not where. In an optical lattice or near an impurity the superfluid response is carried unevenly, and Draeger and Ceperley (Phys. Rev. Lett. 90, 065301 (2003)) define its local density as the correlation of the total winding with the displacements of the links at r, ρ_s(r) = (L/(2dλβ)) ⟨W · Σ_l X_l δ(r - r_l)⟩, which integrates to N times the global fraction. The trap already has its local fraction: `distribution` of `RotationalSuperfluidFraction` returns ρ_s(r)/ρ(r) in bins of r⊥, from the same pass as the global estimate (ADR 0025).

W is not a function of the configuration when links carry image weight (ADR 0019): every average of W is taken as a conditional expectation over the images given the beads. A local estimator has to do the same for the product W X_l, or it is biased in exactly the boxes where the winding is large.

## Decision

- The profile is part of `WindingSuperfluidFraction`, which is parametrised by what it accumulates. `WindingSuperfluidFraction(s)` builds `WindingSuperfluidFraction{GlobalWinding}`, the global fraction alone, whose `observe!` is the estimator as it was before the profile and costs the same. `WindingSuperfluidFraction(s; nbins)` builds `WindingSuperfluidFraction{LocalWinding}`, which also accumulates the profile and is read with `distribution(f) -> (axis, fraction)`, as for `RotationalSuperfluidFraction`. The keywords are resolved to the type at compile time; any keyword other than an integer `nbins` is an `ArgumentError`. `distribution` has no method for the global form, so asking it for a profile is a `MethodError`.
- `distribution` returns the local fraction ρ_s(r)/ρ(r) on the grid of `Density(s; nbins)`, `nbins` per coordinate over the box, as a column-major vector with the bin centres of one axis. The beads are binned by the same function as `Density`, and under the Takahashi-Imada action at the same shifted positions, so the profile times the density of `Density` integrates to N times `estimate(f)`.
- A sample adds to the bin of the first bead of link l the conditional expectation (Σ_a L μ_a ⟨X_la⟩ + Var(X_la))/(2dλβ), with μ = E[W | X] and the image moments of the link (derivations §14), and 1/M per bead to the density of that bin. Summed over the links this is L²E[W² | X]/(2dλβ), N times the global sample, so the sum rule holds configuration by configuration and is tested so.
- Both forms share `winding_sum!`, `image_moments` and `winding_moments`, the formula of E[W | X] and E[W² | X] from the sums over the links. The profile form takes the same global sample as the global form, bit for bit, with the same sums in the same order. When no link has image weight the local weight is L W⁰·Δ_l, and no link is read again unless the path winds. When links have image weight their moments are stored per link in the pass that gives μ, so the image sums are evaluated once for the global and the local estimate.
- There is no default `nbins`: a user who asks for the profile chooses its grid.

Considered and not adopted:

- A separate observable, `LocalSuperfluidDensity`. It would repeat the pass over the links that gives the conditional winding, and the sum rule against the global fraction would hold only between two objects that a user must remember to build together. ADR 0025 rejected the same split for the rotational fraction.
- Returning ρ_s(r) as a number density that integrates to N ρ_s/ρ. It is the quantity of Draeger and Ceperley, but in a lattice it is dominated by the density, and the fraction in the wells and between them, the quantity of interest, would need a second observable and a division of two histograms with their own binning. The ratio reads as the rotational profile does, and ρ_s(r) is the product with `Density` on the same grid.
- One type that always accumulates the profile, with a default `nbins`. Every user of the global fraction would pay for a profile not asked for: 16 particles at M = 100 in two dimensions took 21 µs a sample against 5 µs for the global estimate.
- A runtime switch, or `nbins = 0` as a sentinel for no profile. Both make one type do two things, with a branch in the loop, and the sentinel is a number standing for absence. The type parameter costs nothing at run time and leaves `distribution` undefined where there is nothing to return.
- A second pass over the links after the global estimate that recomputes the image moments of every link, 21 µs a sample on the lattice above, which evaluates the image sums twice where links have image weight; and a single pass that stores the moments and bin of every link in every box, 30 µs there. The form adopted stores the moments only where links have image weight and reads no link again in a box without image weight unless the path winds: 12 µs.
- Binning a link by the nearest-image displacement alone, L W⁰·Δ_l. It is the estimator of the literature and exact when no link has image weight, but where links do it neither sums to the image-averaged global fraction nor agrees with the exact profile.
- A profile along one axis, or in the radius from a centre. The box has no distinguished centre, and a projection is a sum over the grid that a user can take; the grid is the one `Density` uses, so the two combine bin by bin.

## Consequences

- Cost of `observe!` (BenchmarkTools minimum, `lattice_N16_M100`, 16 particles at M = 100 in two dimensions, no link with image weight): 4.5 µs for the global form, as before the profile, and 12 µs with `nbins = 32`. For three particles at M = 4 in a box where every link has image weight (`images_N3_M4`) the global form takes 0.64 µs and the profile form 0.79 µs. Under the Takahashi-Imada action (`takahashi_lattice_N16_M25`) the profile form costs 20 µs, most of it the shifted beads that `Density` computes as well.
- The benchmark `Observables / WindingSuperfluidFraction / <workload>` keeps measuring the global form; the profile form is `Observables / WindingSuperfluidFraction, local profile / <workload>`.
- The profile is tested against exact finite-M results: flat at the global value for free bosons in two dimensions, including a box where every link has image weight, and against the transfer-matrix profile of one particle on a ring with two lattice wells at M = 4 and M = 16 (derivations §14).
- Ideal bosons with exchange in a non-uniform potential have no exact local reference in the suite: the transfer matrix is built for one particle, and a two-boson reference would need the twisted links on the two-dimensional torus with the exchange.
- Under the Takahashi-Imada action the global fraction needs no correction (derivations §17), and the profile is the same estimator at the shifted beads; its order in τ is not established.
- Placing a link at its first bead is a convention; only the weighted average of the profile is the response to moving walls, and the local values can be negative.
