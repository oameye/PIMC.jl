# 0016: API vocabulary and setup

Status: accepted; the result of `estimate` amended by ADR 0024, that of `distribution` by ADR 0042

## Context

The names had grown from the code, not from the physics. `Swap` was the canonical permutation move while the thesis and the worm literature use "swap" for the worm move. Four functions read results (`estimate`, `density`, `pair_distribution`, `cycle_distribution`). `run!(s, moves, n, measurements; weights)` put an integer between two tuples and kept the selection weights in a tuple parallel to the moves. The Integer Lattice Method was an enum of three hard-coded beam tables.

Setup APIs of other packages were compared: Molly.jl (`System`, a simulator, named loggers, `simulate!(sys, sim, n)`), MonteCarlo.jl (`DQMC(model; beta)`, `run!`), Carlo.jl (user callbacks `sweep!` and `measure!`), AbstractMCMC (`sample(model, sampler, N)`) and the DelMaestro worm code (command-line flags, with the time step as input). All separate the model, the algorithm and the observables, and give step counts at the call.

## Decision

- Vocabulary follows the thesis: worldline, bead, time slice, link, sector, observable, estimator. "Move" is kept over "update".
- Moves are verbs: `Displace`, `Reshape`, `Permute`, and the worm moves `OpenClose`, `AdvanceRecede`, `Swap`. Each takes its selection `weight` as a keyword. Its size (`Displace(step)`, `Reshape(slices)`, ...) stays positional although it tunes the move: it is the defining parameter of the move, as the core length is of `HardRodInteraction(a)`, and `canonical_moves` and `worm_moves` set it for most users.
- The driver is `thermalise!(s, moves; steps)` and `measure!(s, moves, observables; steps, every)`. Observables are a tuple or a named tuple. `observe!(o, s)` is the single-sample hook of a user-defined observable.
- Two reading verbs: `estimate(o)` returns `(; mean, error)` of the observable's scalar, `distribution(o)` returns `(axis, values)` of its histogram.
- Every observable is built from the system: `ThermodynamicEnergy(s)`, `VirialEnergy(s)`, `Density(s)`, `PairDistance(s)`, `PermutationCycles(s)`.
- `System` takes the bead count `M` or the time step `τ`, and starts its worldlines within three cloud sizes of a confining potential (`cloud_size`).
- `canonical_moves(s)` and `worm_moves(s)` build fresh move sets sized from the system.
- Exports are the names a user types to set up, run and read a simulation. The abstract types and `BinningAccumulator` are `public` and not exported: a user names them only when extending the package.
- `lattice_angles(n)` computes the beam angles for any field norm, so the norm is runtime data.
- The interaction types share the suffix of `AbstractInteraction`: `NoInteraction`, `HarmonicInteraction`, `ContactInteraction`. "Pair" is the vocabulary of the observable `PairDistance` and of the extension functions `pair_action` and `pair_virial`. No type name carries the dimension; `ContactInteraction` is defined in two dimensions and checks it at construction, like `OpticalLattice`.
- A yes/no declaration of the extension interface reads `has_...` or `is_...`: `has_virial`, `has_gradient`, `has_hessian`, `is_confining`, `is_inversion_symmetric`, `is_exact_propagator`.
- `acceptance_rate(move)` is the fraction of accepted attempts. "Acceptance ratio" is kept for the Metropolis ratio inside min(1, ...).

Considered and not adopted:

- A `Simulation` object owning system and moves. It would enforce that moves belong to one chain, but the loose tuple keeps the call readable and adds no type.
- A `Hamiltonian` type and a box type. The flat keyword list reads like the Hamiltonian of the thesis, and a `box` keyword can be added without breaking anything when a second geometry exists.
- `sample!` for the driver: it collides with StatsBase.
- `seed(s)` for `rng_seed(s)`: an exported `seed` collides with the variable name every script uses.
- `ContactPair` next to `HarmonicPair`: two of three interaction names would agree, and `NoInteraction` has no such form.
- Keeping the declarations as they had grown (`supports_virial`, `confining`, `exact_pair_propagator`): three styles for one kind of function.

## Consequences

Every name above is a breaking change. No deprecations are kept. The golden chains were unchanged by the renames, which shows that the sampler itself is untouched.
