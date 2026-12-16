# 0118. Exact finite-M parameter derivatives

Date: 2026-12-15
Status: Accepted
Related: #146 (Q5), `docs/derivations.md` §33

## Context

Thermodynamic and response properties such as the 1D and 2D Tan contact
($\partial F / \partial g$ and $\partial F / \partial \ln a$), thermodynamic-integration
free-energy differences ($\partial F / \partial \alpha$ along a `ScaledInteraction` ladder),
trap-depth susceptibilities, and chemical-potential derivatives ($\partial \langle O \rangle / \partial \mu$)
are exact derivatives of the finite-$M$ partition function and expectation values with respect
to a Hamiltonian parameter $\theta$. Computing them by finite differences across independent
simulations amplifies statistical noise as $O(\Delta\theta^{-1})$ and requires multiple runs.
Differentiating the sampled finite-$M$ path-integral weight directly yields unbiased,
single-run estimators that are exact at every fixed bead count $M$.

## Decision

1. **Scoped parameter enum `Parameter`.** A closed `@enumx` enum `Parameter` with variants
   `Parameter.Interaction`, `Parameter.Potential`, and `Parameter.ChemicalPotential` selects
   which parameter of a `System` is differentiated, keeping dispatch static, concrete, and
   `--trim=safe` without introducing symbol options or multiple wrapper types.

2. **Public extension interface on potentials and interactions.**
   - Potentials opt in via `has_parameter_derivative(V) = true`,
     `potential_parameter_derivative(V, x)`,
     `potential_and_gradient_parameter_derivative!(dg, V, x)` (for `TakahashiImada` and `Chin`),
     and `hessian_parameter_derivative!(dH, V, x)` (for `VirialEnergy` and `CentroidVirialEnergy`
     under `TakahashiImada` and `Chin`).
     Built-in implementations cover `HarmonicTrap` ($k$), `OpticalLattice` (`depth`), and
     `StandingWaves` (overall amplitude scale $\alpha = 1$).
   - Interactions opt in via `has_parameter_derivative(U) = true`,
     `pair_action_parameter_derivative(U, rr, rr′, dd, τ, λ)`,
     `has_pair_action_mixed_derivative(U)`, `pair_action_mixed_derivative(U, rr, rr′, dd, τ, λ)`,
     `pair_gradient_parameter_derivative(U, rr)`, and
     `interaction_self_energy_parameter_derivative(U)`.
     Built-in implementations cover `HarmonicInteraction` ($\kappa$),
     `LiebLinigerInteraction` ($g$, exact closed-form 1D Tan contact),
     `ContactPropagator` ($\ln a = -2\pi/g_0$, exact 2D Tan contact),
     `EwaldCoulomb` ($g$), `EwaldDipolar` ($D$), and
     `ScaledInteraction` (`scale`, thermodynamic integration).
   - `ContactPropagator` tabulates `dRdlna` and `d2Rdσdlna` in the same `quadgk` pass as `R`
     and `dRdσ` using a 4-component value struct whose quadrature norm `hypot(T, σ dT/dσ)`
     matches `abs(ComplexF64)` identically, sharing all Bessel evaluations while leaving `R`
     and `dRdσ` bit-identical to preserve all golden chains.

3. **Two exported observables.**
   - `FreeEnergyDerivative(s; parameter = Parameter.Interaction)` accumulates
     `action_parameter_derivative(s, parameter) / s.β` in a `BinningAccumulator`, giving
     $\partial F / \partial \theta = \beta^{-1} \langle \partial_\theta S \rangle$ with blocked
     errors, `effective_samples`, and `replica_error`.
   - `ParameterDerivative(s, observable; parameter = Parameter.Interaction)` computes the
     exact finite-$M$ derivative of any scalar observable whose expectation value is
     $\langle A \rangle / \langle B \rangle$ (with $B = 1$ for direct averages) via
     $$\frac{\partial}{\partial \theta}\frac{\langle A \rangle}{\langle B \rangle}
       = \frac{\langle \partial_\theta A - A \partial_\theta S \rangle}{\langle B \rangle}
       - \frac{\langle A \rangle}{\langle B \rangle^2}\langle \partial_\theta B - B \partial_\theta S \rangle,$$
     accumulating the four series in a `HistogramAccumulator(4)` and reading them through the
     delete-one-block jackknife for both autocorrelation-corrected errors and $O(1/k)$ bias
     removal. Under `TakahashiImada` and `Chin`, explicit shifted-bead derivatives are included
     for `PairDistance`, exact mixed derivatives $\partial_\tau \partial_\theta S$ for
     `ThermodynamicEnergy`, and exact explicit virial/centroid-virial derivatives for
     `VirialEnergy` and `CentroidVirialEnergy` (including windowed centroid virial). Both
     observables are batchable in `Chains` and adaptable for `KernelEx` (`HostLoop` and
     KernelAbstractions backends). User observables extend `has_observable_derivative` and
     `observable_sample_and_derivative`.

4. **Hard-core interactions.** `HardRodInteraction(a)` has a $\theta$-dependent domain wall
   where $W \propto (r - a)$, so $\partial_a \ln W \propto -(r - a)^{-1}$ has a logarithmically
   divergent variance; it does not declare `has_parameter_derivative`. Likewise,
   `ScaledInteraction(U, 0.0)` rejects `Parameter.Interaction` when `core_radius(U) > 0`.
   For `ContactPropagator`, the hard-core boundary contribution scales as $O(a^2 \rho(a))$
   which is negligible across its zero-range validity regime ($a / \sqrt{\sigma} \le 0.37$).

## Alternatives not adopted

- **ForwardDiff / automatic differentiation through `pair_action`.** Adds a heavy dependency
  on the hot path, breaks `--trim=safe` simplicity, and cannot differentiate tabulated
  `ContactPropagator` tables without tabulating the analytical $\ln a$-derivative anyway.
- **Six `BinningAccumulator`s for online 3-variable delta-method covariance.** More complex,
  does not handle ratio observables (`GrandCanonical` `PairDistance` or
  `WindingSuperfluidFraction`), and lacks jackknife $O(1/k)$ bias removal for covariance
  products. `HistogramAccumulator(4)` plus `jackknife` handles both direct and ratio
  observables with existing infrastructure, zero hot-path allocations, and automatic `pool!`
  and `state_io` support.
- **Recomputing `dRdlna` in a separate quadrature pass.** Doubles `ContactInteraction` setup
  time for no accuracy gain; the 4-component integrand with matched norm shares all Bessel
  calls and keeps `R` bit-identical.
