# Exact Finite-$M$ Reference Dataset (`v1`)

Versioned dataset of exact finite-$M$ bosonic path-integral observables generated directly from
`test/helpers/` (#14 flagship 1), paired with the ADR 0036 combined pull checker so any PIMC or
bosonic PIMD code (`PIMC.jl`, `droyktton/worm-pimc`, `DelMaestroGroup/pimc`, `i-PI`, etc.) can
validate against exact fixed-Trotter-step values rather than continuum extrapolations.

## Schema (`schema_version=1`)

`v1.tsv` is tab-separated with comment lines prefixed by `#` (including `# schema_version=1`)
followed by a header row:

| Column | Meaning |
|---|---|
| `id` | Unique entry identifier |
| `system` | System family (`ideal_harmonic_trap`, `interacting_harmonic_trap`, `grand_canonical_harmonic_trap`, `periodic_ideal_bosons`, `standing_waves_1d`, `takahashi_imada_harmonic_pair`, `chin_harmonic_pair`, `lieb_liniger_ring`, `lieb_liniger_trap`, `hard_rods_ring`, `inverse_square_trap`, `contact_2d_trap`) |
| `dim` | Spatial dimension $d$ |
| `ensemble` | `canonical` or `grand_canonical` |
| `action` | `primitive`, `takahashi_imada`, `chin`, `pair_product`, or `continuum` (continuum Bethe-ansatz or Busch exact limits, always paired with `M = 0`) |
| `potential` | External potential specification |
| `interaction` | Pair interaction specification |
| `N` | Particle number (`0` in grand canonical, where `capacity` is in `params`) |
| `M` | Number of imaginary-time slices (`0` for exact continuum limits) |
| `beta` | Inverse temperature $\beta$ |
| `L` | Periodic box length (`0.0` for unbounded traps) |
| `lambda` | Kinetic scale $\lambda = \hbar^2 / (2m)$ |
| `params` | Comma-separated model parameters (`omega`, `kappa`, `mu`, `capacity`, `alpha`, `g`, `a`, etc.) |
| `observable` | Observable name (`energy`, `exchange_fraction`, `pair_r2`, `free_energy_derivative`, `greens_function_k0`, `greens_function_k1`, `structure_factor_q1`, `density_itcf_q1_halfbeta`, `particle_number`, `particle_variance`, `compressibility`, `superfluid_fraction`, `rotational_superfluid_fraction`) |
| `exact` | Exact finite-$M$ value (`Float64`) |
| `precision` | Reference numerical precision bound |
| `helper` | Authoritative generator function(s) in `test/helpers/` |

## Usage

Regenerate `v1.tsv` directly from `test/helpers/`:

```bash
julia --project=. benchmark/reference_dataset/generate.jl
```

Validate a code's measurements (`results.tsv` with tab-separated columns `id`, `mean`, `error`)
with the ADR 0036 combined pull checker (`calibrated`, `unbiased`, `allunique`, per-entry $|z| < n_\sigma$):

```bash
julia --project=. benchmark/reference_dataset/check.jl results.tsv
```

Run the built-in 6-entry `PIMC.jl` spot check:

```bash
julia --project=. benchmark/reference_dataset/check.jl --self-check
```
