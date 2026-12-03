# 0023: The box fits the period of the potential

Status: accepted

## Context

The box of a `System` is periodic. A potential that repeats along the axes represents the infinite lattice only when the side L is a whole multiple of its period; otherwise the potential jumps at the boundary and the simulated system is a lattice with a seam. `OpticalLattice(depth, integer_lattice(n))` repeats with period √n along the axes, 5 for n = 25 and √65 for n = 65. The ring-lattice runs of the thesis (arXiv:2406.03959, Ch. 5) used L = 8 for n = 25 and L = 10 for n = 65, and the ring-lattice example used L = 16; none of these is a multiple (#69). Nothing in the package noticed.

The period follows from the beams. V is depth/n² times Σᵢⱼ exp(i(kᵢ - kⱼ)·x), a sum of Fourier components at the wave-vector differences with positive coefficients, so a translation by p along axis d leaves V unchanged exactly when every difference has (kᵢ - kⱼ)_d p ∈ 2πℤ. Some beam sets have no such p: five beams at 72° give components in the ratio of the golden mean. Others are periodic along each axis with periods in an irrational ratio, such as three beams at 120° (2/√3 and 2/3), and no square box fits them.

## Decision

- The potential interface has `periods(V)`, public: empty by default, or one entry per axis, the smallest period along it, `0.0` for a potential constant along the axis and `Inf` for one without a period.
- `OpticalLattice` computes its periods from the wave vectors with Euclid's algorithm on reals. Components below 10⁻⁹ |k|max count as zero, and a period beyond 10⁶ wavelengths counts as none.
- `System` throws an `ArgumentError` at construction when L is not a whole multiple of every nonzero period, to a relative 10⁻⁸ in L, and names the nearest multiple that fits. A seam left by 10⁻⁸ L is far below the discretisation error of any run.

Considered and not adopted:

- Rescaling the lattice to the box, as the `scale` argument of the old code hinted: given L, choose the wave number so that a whole number of cells fits. This changes the physical lattice (its spacing, and with it the recoil energy that sets the units of V₀ and of the temperature) to suit a numerical parameter, silently. A user who means the thesis lattice in a box of 8 would get a different lattice. `scale` stays as the wavelength unit of `OpticalLattice`, chosen by the user, and the box is checked against the result.
- A warning instead of an error. Package code does not print (trimming), and a seam is a different physical system, not a numerical inaccuracy.
- Leaving the check to the user. The defect went unnoticed through the thesis and the example, which is the case for checking it at the boundary.

## Consequences

- Beam sets without a common square period, quasicrystalline or triangular, cannot be simulated in the periodic box. A rational approximant with a square period can.
- No workload, test or benchmark used an incommensurate box (all use the lattice of norm 1, period 1/scale, in boxes that are multiples), so the recorded runs are unchanged. The ring-lattice example moved to L = 10.
- The thesis boxes are rejected. The comparison with the nearest commensurate boxes is recorded in #69 and #65.
