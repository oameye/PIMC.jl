# 0113: Density imaginary-time correlation function (`DensityITCF`)

Status: accepted

Follows ADR 0029 (`GreensFunction`, `MomentumShells`, `MomentumGrid`), ADR 0065 (`HistogramAccumulator`), ADR 0081 (`Chains`), and ADR 0112 (`KernelEx` GPU execution), implementing the density imaginary-time correlation function item (`#146` Q3).

## Context

In continuous-space quantum fluids (liquid $^4\text{He}$, dipolar gases, supersolids, and 2D/3D Bose gases), the dynamic structure factor $S(\mathbf{q}, \omega)$ is probed in PIMC via its Laplace transform, the density imaginary-time correlation function (ITCF):
$$F(\mathbf{q}, \tau) = \frac{1}{\langle N \rangle} \left\langle \hat{\rho}_{\mathbf{q}}(\tau) \, \hat{\rho}_{-\mathbf{q}}(0) \right\rangle, \qquad \hat{\rho}_{\mathbf{q}} = \sum_{p=1}^{N} e^{-i \mathbf{q} \cdot \hat{\mathbf{r}}_p}.$$
At $\tau = 0$, $F(\mathbf{q}, 0) = S(\mathbf{q})$ is the static structure factor; the short-time slope satisfies the $f$-sum rule $-\partial_\tau F(\mathbf{q}, \tau)\big|_{\tau=0^+} = \lambda q^2$; and time-translation plus time-reversal invariance imply $F(\mathbf{q}, \tau) = F(\mathbf{q}, \beta - \tau)$.

The package already provides `AbstractMomenta` (`MomentumShells`, `MomentumGrid`), `momentum_rows`, and `HistogramAccumulator` for `GreensFunction`, as well as `Chains` batching and `Adapt.adapt_structure` for `KernelEx`. `DensityITCF` should reuse those exact mechanisms so there is one canonical momentum-axis convention and one ratio-estimator accumulator across all momentum-space observables.

## Decision

1. **Public API (`src/PIMC.jl`, `src/observables.jl`):**
   - Export `DensityITCF(s::System, momenta::AbstractMomenta = MomentumShells(); nmax::Integer = 1)`.
   - Reuse `momentum_rows(s.dim, Int(nmax), s.L, momenta)` directly, so `MomentumShells()` averages over shells of equal $|\mathbf{n}|$ in the ball $|\mathbf{n}| \le n_{\max}$ and `MomentumGrid()` resolves every wavevector in the cube $|n_a| \le n_{\max}$.
   - `DensityITCF` is a Z-sector observable (`observes(::DensityITCF, current) = (current == Sector.Z)`).
   - `distribution(F)` returns `(; axis = (q, t), mean, error)` where `q` is the momentum axis (`|q|` for shells or `q_a = 2πm/L` for the grid), `t = range(0.0; step = τ, length = M ÷ 2 + 1)` are the non-redundant imaginary-time lags $k\tau$ for $k = 0, \dots, \lfloor M/2 \rfloor$, and `mean`, `error` are `rows × lags` matrices.
   - `sample_count(F)` and `covariance(F; points)` forward to `F.profile`, and `fresh`, `pool!`, and `state_io.jl` work automatically via fieldwise traversal.
   - Under `TakahashiImada`, bead coordinates are read through `observed_slice(s, j)` so the fourth-order shifted-bead estimator is used automatically.

2. **Zero-allocation $O(N M N_q)$ estimator and grand-canonical ratio normalisation (`src/observables.jl`):**
   - Preallocate three concrete work buffers on the observable: `waves` of size `(2nmax + 1) × dim`, `rho` of size `V × M` (`ComplexF64`), and `terms` of size `rows` (`Float64`).
   - For each slice $j = 1, \dots, M$ and active particle $p = 1, \dots, N$, compute `waves[m + nmax + 1, a] = e^{-2πi m x_{a,p} / L}` using a single `cispi` per coordinate and repeated multiplication, then accumulate $\rho_j(\mathbf{q}) = \sum_{p=1}^N \prod_{a=1}^d e^{-i q_a x_{a,p}}$ into `rho[v, j]`.
   - For each lag $k = 0, \dots, \lfloor M/2 \rfloor$, split the periodic slice loop into `1:(M - k)` and `(M - k + 1):M` (avoiding branch/modulo in the inner loop) and accumulate $\operatorname{Re}[\rho_j(\mathbf{q}) \rho^*_{j+k}(\mathbf{q})]$ into `terms[row[v]]`, adding `terms[i] / multiplicity[i]` to the numerator of `profile` at point `k * rows + i`.
   - Add `Float64(M * n)` to the single shared denominator of `profile` and call `end_sample!(profile)`. In `Canonical` ($N$ fixed) this computes $\frac{1}{N M} \sum_j \langle \operatorname{Re}[\rho_j(\mathbf{q}) \rho^*_{j+k}(\mathbf{q})] \rangle$; in `GrandCanonical` ($N$ fluctuating, including $N = 0$ samples) it computes $\frac{1}{\langle N \rangle M} \sum_j \langle \operatorname{Re}[\rho_j(\mathbf{q}) \rho^*_{j+k}(\mathbf{q})] \rangle$ with exact batch-means delta-method error bars.
   - No `@fastmath` is used anywhere in the estimator.

3. **Batching and GPU `KernelEx` support (`src/chains.jl`, `ext/PIMCKernelAbstractionsExt.jl`):**
   - Register `DensityITCF` in `is_batchable_observable`, `batched`, and `chain_observable`, sharing read-only `vectors`, `row`, `multiplicity`, and `q` across chains while batching `waves`, `rho`, `terms`, and `profile`.
   - Define `Adapt.adapt_structure(to, o::DensityITCF{S}) where {S}` in `PIMCKernelAbstractionsExt` so `KernelEx(backend)` executes `DensityITCF` on CPU and GPU backends with bit-identical results to `HostLoop()`.

## Alternatives not adopted

- **Computing $F(\mathbf{q}, k\tau)$ via explicit $O(N^2 M^2 N_q)$ pair sums:** Scales quadratically in $N$ and $M$ instead of $O(N M N_q + M^2 N_q)$ via precomputed Fourier modes $\rho_j(\mathbf{q})$.
- **Storing all $M$ lags $k = 0, \dots, M - 1$:** Doubles the `HistogramAccumulator` memory and error-analysis cost even though $F(\mathbf{q}, k\tau) = F(\mathbf{q}, (M - k)\tau)$ holds identically sample by sample after averaging over all $M$ starting slices $j$.
- **Excluding $\mathbf{q} = \mathbf{0}$ from `MomentumShells`:** Breaks uniformity with `GreensFunction` and `MomentumGrid` (whose regular cube requires $m = 0$) and discards the $\mathbf{q} = \mathbf{0}$ consistency check $F(\mathbf{0}, \tau) = \langle N^2 \rangle / \langle N \rangle$.
- **Dividing each sample by $N$ inside `observe!`:** Biases the `GrandCanonical` ensemble (where $\langle \rho \rho^* / N \rangle \ne \langle \rho \rho^* \rangle / \langle N \rangle$) and fails on $N = 0$ configurations. Using the shared denominator $M N$ in `HistogramAccumulator` is exact in both ensembles.

## Consequences

- `DensityITCF` is covered by the shared workloads (`workloads/workloads.jl`) and trim entry point (`test/trim/public_calls.jl`), keeping inference, zero-allocation, and `--trim=safe` checks active automatically.
- Exact finite-$M$ analytical references for 1D/2D/3D free Boltzmannons, canonical ideal bosons, and truncated grand-canonical ideal bosons are derived in `docs/derivations.md` §30 and verified statistically in `test/observables/density_itcf.jl`.
