# 0050: Takahashi-Imada does not take the total force of a pair potential

Status: superseded by ADR 0066 (the total force is adopted)

## Context

`TakahashiImada` (0021) corrects the external potential and accepts an interaction only when its pair action is the exact two-body propagator (`is_exact_propagator`). A pair potential in the primitive approximation needs the squared total force per slice, (τ²λ/12) Σ_p |F_p|² with F_p = ∇V(x_p) + Σ_{q≠p} ∇U(x_p - x_q), which couples every particle of a slice. Draft PR #100 implemented it for issue #36 without a cache: every move evaluates the term on the slices it changes, at N² pair gradients per slice. Its cost per step was 2.3 to 4.8 times that of the primitive action for N = 2 to 32. It was parked until a measurement showed that the fourth order pays for that cost.

The question is the time to reach a total energy error ε = |bias| + σ, with the bead count M chosen as well as possible for each action.

### Method

Trapped bosons in two dimensions (ħ = m = ω = 1, λ = 1/2), β = 4, `canonical_moves`, thermalised and then measured with one sample every 4N steps. All runs used the code of #100.

- **Pair potentials.** The harmonic pair κr²/2 at (N, κ) = (4, 1), (16, 1) and (8, 4) is a test case with exact finite-M energies for both actions: N bosons at ω′ = √(1 + Nκ) with the centre-of-mass mode replaced (the references of #100). The stand-in for a realistic short-range repulsion is a stiff Gaussian, U(r) = g exp(-r²/2a²) with g = 20 and a = 0.25, at N = 8. It is written as a user interaction with `pair_gradient` and `pair_virial`, and its curvature g/a² = 320 sets the time step.
- **Bias.** For the harmonic pair it is exact. For the Gaussian, E∞ = 18.034 ± 0.006 comes from a joint weighted fit of both actions over τ ≤ 0.13: E∞ + aτ² + bτ⁴ for the primitive action and E∞ + cτ⁴ + eτ⁶ for Takahashi-Imada, with χ²/dof = 0.74. Including τ = 0.25 gives χ²/dof = 25, so the fit is used for M ≥ 31 only. |bias| is replaced by its running maximum from large M down, so that no target is met at an accidental sign change of the bias.
- **Statistics.** s²(M) = steps × error² is the variance per step including autocorrelation, from `estimate`. It comes from one long run per M for the harmonic pair and three seeds of about 300 s each for the Gaussian, at M = 16 to 512 for the primitive action and M = 4 to 128 (Gaussian 8 to 256) for Takahashi-Imada. The runs ran on a shared machine, so only their step counts are used. Every harmonic mean agrees with its exact finite-M value within 3σ.
- **Time.** t(M) is the time per step of the same chain with its estimator. It was measured in one process on one thread, with the actions alternated over three rounds and the median taken, on a machine with load average 2 to 4 on 12 cores.
- **Cost.** cost(ε) = min_M t(M) s²(M) / (ε - |bias(M)|)², with t·s² interpolated in log M.
- **Estimators.** The primitive action is given its better estimator, `VirialEnergy` or `ThermodynamicEnergy`. Takahashi-Imada has only `ThermodynamicEnergy` with a pair potential (see below).

### Measured

Time per step, Takahashi-Imada over primitive, at M = 128: 2.9 (harmonic, N = 4), 3.9 (harmonic, N = 8, κ = 4), 6.1 (harmonic, N = 16) and 3.9 (Gaussian, N = 8). The variance per step of `VirialEnergy` does not grow with M. That of `ThermodynamicEnergy` grows roughly in proportion to M under both actions: from M = 16 to 128 by a factor 9.5 (primitive, N = 4) and 14 (Takahashi-Imada, N = 4).

Time to reach a relative energy error ε (bias plus one standard error) in seconds, at the optimal M given in brackets. The gain is the better primitive estimator over Takahashi-Imada; above one, Takahashi-Imada is faster:

| system | ε | primitive, thermodynamic | primitive, virial | Takahashi-Imada | gain |
|---|---|---|---|---|---|
| harmonic, N = 4, κ = 1 | 10⁻² | 0.34 (51) | 0.093 (64) | 0.025 (12) | 3.8 |
| | 10⁻³ | 219 (165) | 41 (197) | 6.8 (20) | 6.0 |
| | 10⁻⁴ | 3.0·10⁵ (481) | 9900 (774) | 2400 (37) | 4.1 |
| harmonic, N = 16, κ = 1 | 10⁻² | 1.5 (106) | 0.38 (149) | 0.17 (22) | 2.3 |
| | 10⁻³ | 1200 (311) | 102 (402) | 56 (37) | 1.8 |
| | 10⁻⁴ | 1.4·10⁶ (981) | 3.3·10⁴ (1270) | 2.6·10⁴ (67) | 1.3 |
| harmonic, N = 8, κ = 4 | 10⁻² | 1.0 (127) | 0.52 (189) | 0.091 (30) | 5.7 |
| | 10⁻³ | 1600 (481) | 118 (673) | 40 (52) | 2.9 |
| | 10⁻⁴ | 9.2·10⁵ (1518) | 2.6·10⁴ (2127) | 1.5·10⁴ (96) | 1.7 |
| Gaussian, N = 8, g = 20, a = 0.25 | 10⁻² | 13 (189) | 2.7 (255) | 1.8 (33) | 1.5 |
| | 3·10⁻³ | 450 (343) | 52 (444) | 67 (73) | 0.77 |
| | 10⁻³ | 1.2·10⁴ (586) | 790 (774) | 1040 (100) | 0.76 |

The measured points of the Gaussian support the fit without it:

- **At ε = 10⁻².** Takahashi-Imada at M = 32 is 0.28 % low. The primitive action at M = 256 is 0.14 % low. Their times to the target are 1.9 s and 2.4 s.
- **At ε = 3·10⁻³.** The primitive action at M = 512 is unbiased within 0.07 % and needs 39 s. Takahashi-Imada needs 72 s at M = 64, where it is 0.1 % high, and 117 s at M = 128.

The Gaussian gains carry the uncertainty of the fitted bias of Takahashi-Imada. Its τ⁴ and τ⁶ coefficients rest on four points, so the gains below one are uncertain by about a factor of two. They are not a clear gain either way.

What the table shows:

(i) **The bead count falls as expected.** Takahashi-Imada needs 4 to 20 times fewer beads, more so for tighter targets. The fourth order of #100 is real.

(ii) **The gain shrinks with N.** A slice under the total force costs N² pair gradients where a link costs N pair actions. At N = 16 the time per step is six times that of the primitive action, and the gain is 1.3 to 2.3. The trend predicts no gain from N ≈ 32 on, and helium-like systems have more particles than that.

(iii) **The gain shrinks for a stiff short-range repulsion,** the case the action was meant for. The force term of a stiff core is large, so Takahashi-Imada keeps a sizeable τ⁴ error up to M ≈ 64 (0.3 % at M = 32). Meanwhile the primitive action with the virial estimator pays no variance for its larger M. The result is 1.5 at 1 %, and no gain at the 0.3 % and 0.1 % that an energy study aims for.

(iv) **The estimator is part of the cost.** With a pair potential, Takahashi-Imada has only the thermodynamic estimator, whose variance grows with M. The primitive action uses `VirialEnergy`, whose variance does not. The virial form under Takahashi-Imada needs the Hessian of the total potential energy: (τ²λ/12) Σ_p x_p·∂_p(Σ_q |F_q|²) involves Σ_q H_pq F_q, a pair Hessian contracted with the total force on the partner. It is the same three-body coupling as the action and costs N² pair Hessians per slice per sample. #100 refuses `VirialEnergy` for this combination for that reason. As long as that holds, every gain above rests on the thermodynamic estimator at a small M.

## Decision

`TakahashiImada` keeps accepting an interaction only when it is an exact two-body propagator (`is_exact_propagator`). A pair potential in the primitive approximation stays refused at construction, as before. PR #100 is not merged, and issue #36 is closed as not planned.

The measured gain does not justify the cost. It is 4 to 6 only for a few particles in a smooth pair potential, which is a test case. It is 1.3 to 2.3 at N = 16 and falls with N. On a stiff short-range repulsion it is 1.5 at a 1 % target and absent at tighter ones. Against that stand about 800 lines that touch all six moves, a force term that the grand-canonical `Insert` and `Remove` would also need, and an energy estimator restricted to the thermodynamic form.

## Not adopted

- **#100 as it is (option 4 of its record: no cache, N² pair gradients per changed slice),** for the measurement above.
- **The cache of pair gradients (dim × N × N × M, option 2 of #100).** It lowers a proposal from N² to N pair gradients per changed bead. At N = 16 it would bring the time per step down from 6.1 times the primitive action towards the ratio of small systems (2.9 at N = 4). On smooth potentials that could raise the gain at N = 16 towards the 4 to 6 of N = 4; this was not measured. It does not change (iii) or (iv), and it repeats the machinery of the pair cache (0017) in every move. It is the first step if a smooth many-body pair potential becomes a use case.
- **A virial estimator under Takahashi-Imada with a pair potential.** It needs `pair_hessian` in the interaction interface and N² pair Hessians per sample. It would remove (iv), not (ii) or (iii).
- **The total force as an option for small systems only.** A model choice that pays only below some N and above some error target is a trap for users. The primitive action with `VirialEnergy` is within a factor of 2.3 at N = 16 and ahead at tight targets on the stiff repulsion.

## Consequences

- A stiff short-range interaction gets its fourth order from an exact pair propagator, as the contact interaction does (0026). `TakahashiImada` then corrects the external potential, and the pair term needs no correction (0021). A tabulated pair-product action for a smooth potential such as Aziz helium is the route for a helium-like use case. It is also the standard one: its pair term is exact for two particles at every τ, so the bias left comes from three-body correlations and the external potential.
- `pair_gradient` and `has_gradient` for interactions, and the total-force references of #100 (N bosons with a harmonic pair under Takahashi-Imada), stay out of the package. The references are in the history of #100 if the question returns.
- The measurement was taken with the code of #100. Its harmonic references reproduce every sampled mean, so the cost comparison rests on a correct sampler.
