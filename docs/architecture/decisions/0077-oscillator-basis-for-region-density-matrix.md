# 0077: Smooth oscillator basis for the one-body density matrix

Status: accepted

## Context

`RegionDensityMatrix` projects the one-body density matrix onto orthonormal indicators. In three dimensions its default grid has five cells per axis, and refining a grid grows the number of accumulated matrix elements quadratically. A smooth basis can resolve a trapped cloud with fewer functions, but oscillator orbitals restricted to the simulation box are not exactly orthonormal.

## Decision

Add `OscillatorBasis(; length, nmax)` for the Cartesian product of three-dimensional harmonic-oscillator states with each Cartesian quantum number in `0:nmax`. `length` is an explicit runtime oscillator length, independent of the potential type, and `nmax` is bounded by 10 so the packed matrix remains within `HistogramAccumulator`'s one-million-point limit.

The basis functions are the normalized full-line oscillator functions restricted to the box `[-L/2, L/2)^3`. This is a valid finite-dimensional subspace of the simulation box. Compute its Gram matrix S by one-dimensional quadrature and tensor products. Accumulate the projected matrix A from the symmetrised endpoint products and read occupations from the symmetric generalized eigenproblem A v = λ S v. Return S from `distribution`; normalize the orbital coefficients by vᵀ S v = 1.

## Not adopted

- **Periodize each oscillator orbital by summing images.** This imposes periodic smoothness at the box boundary but requires an image-tail tolerance and image-count rule, especially for the highest retained oscillator state. The finite-box restricted basis avoids introducing that second approximation and its parameters.
- **Orthogonalize the restricted orbitals before sampling.** This transforms every endpoint evaluation and changes the basis used by the estimator. The generalized eigenproblem keeps the physical oscillator functions as the user-facing basis and handles their overlap only in the reader.
- **Use a total-energy cutoff or an isotropic-trap-derived length.** A total-energy cutoff changes the state count nonuniformly between axes; deriving the length from a specific potential couples a basis choice to model internals. The rectangular cutoff and explicit length are simple, reproducible runtime inputs.

## Consequences

- A gap-one sample with K oscillator functions accumulates K(K + 1)/2 values, compared with one value for the indicator basis. This reader is intended for modest oscillator cutoffs when a 3D cell grid is too coarse.
- The finite-box overlap can become ill-conditioned when many high oscillator states are retained in a small box; the constructor must reject a numerically singular overlap.
- The basis represents smooth functions in the box interior. Their restriction need not match across opposite box faces; a periodicized basis remains a separate design if boundary smoothness becomes necessary.
- Exact finite-M tests compare the projected matrix against the transfer-matrix reference and its generalized eigenvalue.
