# 0090: Population annealing on Replicas and KernelEx

Status: accepted

## Context

Low-temperature path integral Monte Carlo and frustrated or deep-lattice landscapes suffer
from slow mixing when a single Markov chain is thermalised directly at the target inverse
temperature `β_K`. Population annealing (PA, Hukushima and Iba 2003; Machta 2010; Wang,
Machta and Katzgraber 2015) runs an ensemble of `R` replicas along a schedule of inverse
temperatures `β₀, β₁, ..., β_K`, reweighting and resampling the population at each stage
and equilibrating each replica with Markov chain moves. Besides improving equilibration, PA
produces an estimate of the partition-function ratio `Z_M(β_K) / Z_M(β₀)` and hence the
dimensionless free-energy difference `Δ(βF) = -ln(Z_M(β_K) / Z_M(β₀))`.

`Replicas` and `KernelEx` (ADRs 0086 and 0087) already hold `R` independent chains on CPU
threads or on a GPU via KernelAbstractions. This ADR decides how population annealing fits
onto `Replicas` and `KernelEx` without duplicating physics or moving full bead arrays across
the host-device bus on every stage.

## Decision

**One public entry point and concrete result.** `anneal!(r::Replicas, schedule;
steps_per_stage, executor = KernelEx(HostLoop()), thermalise_initial = 0)` runs population
annealing along `schedule = [β₀, β₁, ..., β_K]` at fixed bead count `M` (`τ_k = β_k / M`),
updating `r` in place to `β_K`, and returns an `AnnealingResult` with concrete fields:
`schedule`, `log_Z_ratio`, `free_energy_diff`, `stage_log_Q`, `entropic_family_size`, and
`mean_square_family_size`.

**Exact finite-M importance weights.** At fixed `M`, changing `τ = β / M` changes the
free-particle propagator normalisation `(4πλτ)^(-dNM/2)` as well as the torus kinetic links,
external potential (plus Takahashi-Imada gradient or total-force terms), and pair actions.
`log_weight_ratio(s, τ_new)` evaluates the exact log-ratio
`ln(W_M(X; τ_new) / W_M(X; s.τ))` in `Float64`, including `(dNM/2) ln(τ_old / τ_new)` and
`torus_log_propagator` periodic images (docs/derivations.md §25). Omitting the kinetic
normalisation cancels in fixed-`β` expectations but biases `ln(Z_M(β_K) / Z_M(β₀))` by
`(dNM/2) ln(β_K / β₀)`.

**Systematic resampling and family diagnostics.** At each stage, log-weights are stabilised
by `m = max_c ln w_c` before accumulating `ln Q_k = m + ln((1/R) Σ_c exp(ln w_c - m))`.
Parents are drawn by systematic resampling with a single uniform draw from an explicit
`Xoshiro` seeded from the first replica's generator, keeping resampling reproducible and
lower-variance than multinomial resampling. Ancestral lineages are tracked from the initial
population `1..R` to report both the entropic family size
`ρ_s = R exp(Σ_f (n_f/R) ln(n_f/R))` and the mean-square family size
`ρ_t = R Σ_f (n_f/R)²`.

**Frozen move sizes during annealing stages.** If `thermalise_initial > 0`, move sizes are
tuned during the initial thermalisation at `β₀`. During every annealing stage
`k = 1, ..., K`, equilibration runs with frozen move sizes (`tune = false`), preserving
exact detailed balance at each stage so the importance weights `Q_{k+1}` carry no
adaptive-MCMC bias.

**Device-resident execution on `KernelEx`.** On `KernelEx`, the `Chains` batch is uploaded
to the device once before stage 1 and downloaded once after stage `K`. Two small
KernelAbstractions kernels (`pa_weights_kernel!` and `pa_resample_kernel!`) call the same
core `log_weight_ratio`, `copy_chain_positions!`, and `refresh_caches!` functions on
`chain(b, c)` as the CPU paths. Only `R` `Float64` log-weights move device-to-host and `R`
`Int` parent indices move host-to-device at each stage; log-sum-exp, systematic resampling,
and family diagnostics run on the host in `O(R)` time.

**Boundary validation.** `anneal!` requires a canonical Z-sector `Replicas` whose current
`β` matches `schedule[1]`, at least two positive finite temperatures, box lengths satisfying
the image and pair-propagator bounds at every `β_k`, and an interaction valid at every
`τ_k` (checked via `prepare_interaction`, which rejects `τ`-tabulated propagators with an
`ArgumentError`).

## Alternatives not adopted

**Annealing by changing `M` at fixed `τ`.** Changing `M` changes array shapes and requires
inserting or removing time slices with bridge proposals, which is a different algorithm
(dimension-changing SMC). Fixed-`M` annealing reuses the exact `Chains` storage and `System`
shape invariant across all stages.

**Resampling on the device with parallel prefix sums.** Log-sum-exp and systematic
resampling touch only `R` scalars per stage. Running them on the host avoids device-side
reduction kernels and keeps the `PIMCKernelAbstractionsExt` extension minimal and backend-agnostic.

**Adaptive step tuning inside annealing stages.** Tuning `Displace` and `Reshape` sizes
inside each stage would make the Markov kernel non-stationary right before evaluating
`Q_{k+1}`. `Reshape` and `Permute` already scale their free-particle bridges with `τ_k`
automatically through `levy_bridge!`.
