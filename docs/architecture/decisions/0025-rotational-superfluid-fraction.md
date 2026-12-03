# 0025: The superfluid fraction of a trap is the exact curvature of ln Z_M under rotation

Status: accepted

## Context

The winding estimator (`WindingSuperfluidFraction`, derivations §14) needs paths that wind around a periodic box, and it reads zero in a trap. A trapped system needs the response to a rotation instead: the non-classical rotational inertia ρ_s/ρ = 1 - I/I_cl, with I = (1/β) ∂² ln Z/∂ω² and I_cl = m⟨Σ r⊥²⟩. The literature estimator (Sindzingre, Klein and Ceperley 1989) is ρ_s/ρ = 4m²⟨A²⟩/(βħ² I_cl), with A the area the paths sweep. Every physics change here is tested against an exact finite-M result, and for ideal bosons in an isotropic trap Z_M(ω) = Tr[ρ_τ^M e^{βωL_z}] is closed form (derivations §15).

## Decision

- `RotationalSuperfluidFraction(s; nbins, rmax)` estimates
  ρ_s/ρ = ⟨Σ_links |Δr⊥|²/(4λM) + A²/(λ²β)⟩ / ⟨Σ_beads r⊥²/(2λM)⟩,
  the second derivative of ln Z_M(ω) for the path integral whose links rotate by -iτω, at the bead count of the run. The link term is what the second derivative of each rotated link adds besides the area; it tends to Nτ for free links and vanishes as τ → 0, where the estimator becomes the literature formula.
- The two estimators are named for the response they measure, `WindingSuperfluidFraction` and `RotationalSuperfluidFraction`. Neither is the default: the two are different quantities where both are defined (one trapped particle has a positive rotational fraction without exchange), so no plain `SuperfluidFraction` exists.
- It is a separate type from `WindingSuperfluidFraction`. Its constructor requires a confining potential and at least two dimensions; it also requires the half side L/2 to be at least six single-particle cloud sizes (`cloud_size`, which the potential must implement), through the check and the margin the virial estimator uses (`check_cloud_in_box`), so that one bound on the box serves every estimator derived for a cloud away from its faces. One particle in the 2D trap at β = 1 reads 17 standard errors off at 2.9 cloud sizes and agrees within 1 % errors from 4.8 on. The bound is necessary, not sufficient: with a repulsive interaction the cloud is wider than `cloud_size` reports.
- The ratio of two averages is accumulated by `RatioAccumulator` (public since ADR 0024, a building block like `BinningAccumulator`): three `BinningAccumulator`s of a, b and a + b, whose block variances give the variance of the linearised series a - R b at every blocking level. The error is the delta-method error under the same plateau rule as every other observable.
- `distribution` returns the local fraction ρ_s(r)/ρ(r) in bins of r⊥, from the same per-link and per-bead pieces as the global estimate: with one bin it is the global fraction.

Considered and not adopted:

- The literature formula 4m²⟨A²⟩/(βħ²I_cl). It has no exact finite-M reference, and at finite M it is not the curvature of ln Z_M: for one particle in the 2D trap at β = 1, M = 10 it reads 0.106 where the curvature is 0.148, a Trotter-size difference that a test against an exact value at the same M would have to tolerate.
- One `SuperfluidFraction` that picks the winding or the area estimator from `is_confining`. The two are responses to different perturbations (moving walls, rotation), differ in a finite system, and each is meaningless where the other applies; a single name would hide which one a user measured.
- The mean of the per-sample ratio a/b. It is a different quantity, biased at every run length, and has no exact reference.
- Jackknife over stored blocks for the ratio error. It needs the block series in memory; the three running accumulators give the same delta-method error in constant memory and share the blocking of every other observable.
- A local density as its own observable. It would repeat the pass over the links and the area of the global estimate, and its only check is that it sums to the global value, which holds by construction when both come from one pass.
- Averaging the link terms over periodic images, as the energies do (ADR 0022). The rotation is not a symmetry of the torus, so there is no rotated torus propagator to differentiate; where a link has image weight the cloud is not a trap in free space and the estimator does not apply.

## Consequences

- The estimator is tested against the exact rotating trap at the M of the run: one particle, and three bosons in two and three dimensions with the canonical and worm moves.
- It is exact only in a box far larger than the cloud. In a box the cloud reaches, it reads a different number (0.19 and 0.37 against 0.148 for L = 6 and 4 in the case above); the constructor refuses such a box for the cloud of one particle, and a wider interacting cloud remains the responsibility of the user.
- The local fraction depends on a convention: a link is binned at its first bead. Only its weighted average is a response to rotation.
- With the effective sample size of `estimate` (ADR 0024), the ratio's is that of the linearised series: n_eff = Var(z)/error² with z = (a - R b)/⟨b⟩ at level one, so that it counts the independent samples the reported error stands for, as for any other observable, and is zero when z does not fluctuate.
