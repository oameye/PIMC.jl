# 0079: The sampling interval of `measure!` is tuned by `thermalise!`

Status: accepted

## Context

`measure!` took one sample of every observable after each `every` moves, 10 by default. A
sample of an observable that reads the whole configuration, such as `ThermodynamicEnergy`,
evaluates the terms of every bead once, as a sweep does: it costs about one sweep,
S = N·M/m steps for windows of m beads. Ten steps is a fixed fraction of a sweep only at one
system size, so the default spent most of a run measuring once N grew.

Bulk ⁴He in the comparison with other codes (#14) shows it: HFDHE2 at the equilibrium
density, N = 16, T = 2 K, τ = 0.01 K⁻¹, primitive action, worm moves, one core of a Xeon
Gold 6248. At `every = 10` the energy took 65 % of the profile, and the efficiency
κ = 1/(σ²t) of the energy was 2.7·10⁻³ (canonical) and 2.1·10⁻³ (grand canonical). At
`every = 100` it was 6.2·10⁻³ and 6.0·10⁻³, at `every = 1000` 6.0·10⁻³ and 5.1·10⁻³; at
N = 32, `every = 1000` beat `every = 100` by 1.34 (canonical) and 1.6 (grand canonical).
The grand-canonical worm code of droyktton/worm-pimc reached 5.3·10⁻³ at N = 16, and at
`every = 10` it was 2.5 times more efficient than PIMC.jl for that reason alone.

The best interval depends on the system twice: on the cost c of a sample and on the
autocorrelation time τ of what is measured, which ranges from under a sweep in a small hot
gas to thousands of sweeps near a transition.

## Decision

Sampled every k steps, a series with autocorrelation e^{-t/τ} gives a mean whose variance
over a run of T steps is ∝ (k/T) coth(k/2τ), and the run costs ∝ T(1 + c/k) in units of a
step. Their product, (1 + c/k) k coth(k/2τ), is the inverse efficiency; it falls as 2τc/k
for small k, grows as k for k ≫ τ, and its minimum is at k* ≈ (6cτ²)^{1/3} when c ≪ τ
(`docs/derivations.md` §16).

- `thermalise!` measures τ of the energy over its second half, sampled every four sweeps in
  closed configurations, and stores the integer k that minimises the product, with c one
  sweep, in the `System`. Observing draws no random number, so the chain is unchanged.
- `sampling_interval(s)` reads it; it is one sweep until `thermalise!` sets it, and stays as
  it was when the probe has fewer than 64 samples.
- `measure!` and `measure!` with `Until` take it as the default of `every`. An explicit
  `every` is used as before. `Until` rounds its chunk up to a multiple of `every` instead of
  rejecting a chunk that is not one.

This follows the rule that tuning happens during thermalisation and is frozen during
measurement: within one `measure!` call every sample has the same spacing, so each carries
the same share of the run and the blocking of `estimate` is unchanged.

## Not adopted

- **A fixed default scaled with the size** (one sweep, ten sweeps, or 20N steps). k* grows
  as τ^{2/3}, and τ spans three orders of magnitude between systems, so any fixed rule is
  off by more than ten somewhere: one sweep spends a third of a helium run measuring, ten
  sweeps sample a fast gas five times more sparsely than its autocorrelation allows.
- **Adapting the interval during `measure!`.** Samples taken before the interval grows are
  denser than later ones, and each counts once in the mean, so the early part of the run
  weighs more than its length; the variance grows by the ratio of the spacings.
- **A short unrecorded pilot inside `measure!`.** It needs no storage, but costs a fixed
  share of every call, also of the many short calls of a chunked run, where `thermalise!`
  already spends steps that record nothing.
- **Timing the observables to measure c.** It would make the schedule, and with it the
  samples, depend on the machine. One sweep is the cost of an observable that reads the
  configuration to within a factor of two, and k* depends on c as c^{1/3}.

## Consequences

Every run that used the default interval samples on a different schedule: estimates from
those runs change within their errors, and the recorded reference results are re-recorded
for this reason. An observable much cheaper than a sweep, such as `ParticleNumber` alone, is
sampled more sparsely than its own optimum, which costs at most the information between
samples spaced below τ.

## Validation

Bulk ⁴He as above, κ in 10⁻⁴, the interval chosen by `thermalise!` in brackets. Runs on
shared Cascade Lake nodes, where κ scatters by about ±15 % between runs.

| N | ensemble | every = 100 | every = 1000 | tuned |
|---|---|---|---|---|
| 16 | canonical | 50 to 62 | 56 to 60 | 49 (910) |
| 16 | grand canonical | 55 to 60 | 47 to 51 | 51 (1069) |
| 32 | canonical | 5.3 | 7.1 | 7.5 (2089) |
| 32 | grand canonical | 2.5 | 4.0 | 4.0 (2265) |
| 64 | canonical | 0.38 | 0.66 | 1.05 (4062) |
| 64 | grand canonical | 0.33 | 0.65 | 0.64 (2696) |

At `every = 10` the N = 16 runs reach 27 (canonical) and 21 (grand canonical). The tuned
interval matches the best fixed one at N = 16 and 32 and in the grand-canonical N = 64 case, and beats it by 1.6 in the canonical one. For
N = 16 canonical it chose 910 steps, against k* = 915 from the measured sample cost of
19 steps and τ = 2600 steps.
