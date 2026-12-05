# 0064: One scaled Bessel function for the inverse-square and squared pair propagators

Status: accepted; amends the construction of ADR 0057

## Context

Two implementations computed e⁻ᶻ I_ν(z). The squared pair table (ADR 0057) took
φ = √(2πz) e⁻ᶻ I_ν and z φ′ for its free radial propagator from its own Hankel series above
z = 30 + ν² and from `SpecialFunctions.besselix` below, with z φ′ from the recurrence form
√(2πz) ((1/2 + ν - z) Ĩ_ν + z Ĩ_{ν+1}). The inverse-square propagator (ADR 0059) has
`scaled_besseli`, on Base alone, in four regions (Debye, Hankel, power series, Miller), measured
to 5·10⁻¹⁵ of the scale 1/√(2πz).

Measured against the power series in 512-bit arithmetic for 0 ≤ ν ≤ 70 and z up to 10⁴, the
values of `scaled_besseli` are within 10⁻¹⁴ of the scale and those of the squared table within
3·10⁻¹⁴. The slope differs more: the recurrence form cancels to (ν² + 1/4)/(2z) of its
terms, so z φ′ from it is off by about 10⁻¹⁶ z, which reaches 5·10⁻¹¹ at z = 10⁴. The start
of the squaring, at σ/2^K, reaches such z. The squared table was accurate in its Hankel region
(z ≥ 30 + ν²) and lost up to 4·10⁻¹² below it, where `besselix` fed the recurrence.

## Decision

- `scaled_besseli_slope(ν, z)` returns Ĩ_ν and z d/dz[√z Ĩ_ν]/√z from the four regions of
  `scaled_besseli`, which is its first element, bit for bit as before. Where Debye's or
  Hankel's expansion applies the slope is its term-by-term derivative; in the power series and
  Miller's region (z ≤ 40) the recurrence form, with Ĩ_{ν+1} from the ratio f_{n+1}/f_n of the
  recurrence itself, loses at most a factor of order 40. Measured: within 10⁻¹⁴ of 1/√(2πz)
  (derivations §19). It is `public` so that the test checks it directly.
- `free_radial` and `channel_count` of the squared table call it; its own Hankel series and the
  `besselix` import are deleted. SpecialFunctions stays for `besselj0` and `bessely0` of the
  two-dimensional contact table.
- The value path of `scaled_besseli` is unchanged in arithmetic and speed, so the
  inverse-square pair action is bit-identical.

Effect on the squared tables: every channel count is unchanged (helium 43 and 70 channels,
hard core 39). Table entries move by the rounding the table already amplifies by e^t near the
angle cutoff (derivations §20): at u > -5, at most 1.1·10⁻⁵ in u and 9·10⁻³ in ∂u/∂τ on helium
(rmax = 6 Å, τ = 0.025 K⁻¹, 12 squarings), less than reordering one product in `free_radial`
moves it (8·10⁻⁵ in u). Entries below u = -15, deep in the core at backward angles, are not resolved by
either implementation and move by several units between them.

Considered and not adopted:

- **Calling `scaled_besseli` twice, for ν and ν + 1.** One function and no new code, but z φ′
  loses a factor of z at large z (5·10⁻¹¹ at z = 10⁴), which moved ∂u/∂τ of the helium table by
  up to 2·10² at u > -5.
- **Keeping the squared table's Hankel series and `besselix`.** Two implementations of one
  function with different stopping rules and accuracy statements, a SpecialFunctions call on
  the setup path, and the slope lost to the recurrence below z = 30 + ν².
- **A slope only for the Hankel region.** Debye's region covers the high channels at the large
  z of the squaring start, where the recurrence form loses a factor of z/ν².
