# Path Integral Monte Carlo

PIMC.jl is a Julia package that implements the **ab-initio continuous path integral Monte Carlo method**, as presented by *D. Ceperley (1995)* and *Boninsegni, et al. (2006)*.
The method provides an efficient way to compute quantum-mechanical properties of a many-body system at **finite temperature**.

The **continuous path integral Monte Carlo** method is a statistical technique that uses random sampling to compute properties of a quantum system. In this method, the quantum partition function is approximated by a classical statistical mechanical system in which the particles are represented by continuous paths in imaginary time. The method takes advantage of the fact that at high temperatures, the quantum paths are relatively smooth and can be well approximated by classical paths. 

In PIMC, the continuous paths are sampled using a Monte Carlo algorithm, which generates a set of random paths that are used to estimate the thermodynamic properties of the system. The key idea is to weight each path according to its quantum mechanical probability, so that the statistical average over all paths approximates the true quantum mechanical average. The method has been shown to be highly efficient and accurate, making it a powerful tool for studying many-body quantum systems.


## Installation

PIMC.jl requires Julia 1.13. Start the Julia REPL and run:

```julia
] add https://github.com/oameye/PIMC.jl
```

## Usage

```julia
using PIMC

# two bosons in a 2D harmonic trap with a harmonic pair interaction U = κr²/2
s = System(HarmonicTrap(1.0), HarmonicPair(2.0); N = 2, M = 10, β = 1.0, L = 8.0, seed = 1)
moves = (CenterOfMass(1.0), Reshape(5), Swap(5))
energy, cycles = Energy(), PermutationCycles(s)

thermalise!(s, moves, 20_000)                  # tunes move sizes, no measurements
run!(s, moves, 300_000, (energy, cycles))      # frozen move sizes, measures every 10 moves

estimate(energy)    # (mean, error corrected for autocorrelation)
estimate(cycles)    # fraction of particles in exchange cycles
```

A `System` combines an external potential (`FreeSpace`, `HarmonicTrap`, `OpticalLattice`,
or a user subtype of `AbstractPotential`) with a pair interaction (`NoInteraction`,
`HarmonicPair`, `ContactInteraction2D`, or a user subtype of `AbstractInteraction`). Moves
and measurements are passed as tuples, so the Monte Carlo loop is statically dispatched and
allocation-free.

Permutations can also be sampled with the canonical worm algorithm, which opens one
worldline and reconnects its head locally:

```julia
moves = (CenterOfMass(1.0), Reshape(5), OpenClose(9), AdvanceRecede(3), WormSwap(5))
```

Measurements are then taken only while every worldline is closed (`sector(s) == Sector.Z`);
the sector weight of `OpenClose` is tuned during `thermalise!` and frozen in `run!`. The
derivations of every acceptance are in `docs/derivations.md`.

The `examples` folder has its own environment:

```sh
julia --project=examples examples/harmonic_trap.jl
julia --project=examples examples/ring_lattice_density.jl
```

## Tests

```sh
make test      # ordinary suite, in parallel with ParallelTestRunner
make quality   # static contracts in test/quality/ (list: make gates)
```

The scenario tests compare against exact finite-bead results of the primitive action (energies,
pair distances and exchange probabilities of trapped particles with and without a harmonic
pair interaction), so they detect sampling bias independently of the Trotter error.

## Benchmarks

The suite in `benchmark/` is grouped as category / scenario / parameter: `Moves` (each move
alone, per workload), `Sweeps` (the full move set with measurements), `Measurements`,
`Scaling` (particle number with and without pair pruning, bead number), `Kernels` (bridge,
potentials, pair actions) and `Setup` (system construction, propagator tables). The history of
`main` is charted at <https://oameye.github.io/PIMC.jl/benchmark/>; pull requests are compared
with their base in the job summary of the Benchmark workflow. Locally, `make benchmark` saves
each run under `benchmark/results/` and prints its ratio to the previous run.

## Contributing
We welcome contributions to PIMC! If you'd like to contribute, please follow these steps:

Fork the repository on Github
Clone your fork to your local machine
Create a new branch for your changes
Make your changes
Commit your changes and push the branch to your fork on Github
Create a pull request to merge your changes into the main repository
We appreciate any contributions, whether it be fixing bugs, adding new features, or improving the documentation.

## Similar packages

* https://github.com/DelMaestroGroup/pimc 
* https://github.com/QuantumBFS/Pathintegral-QMC.jl
* https://github.com/amaciarey/PathIntegralGroundState

## License
PIMC is released under the MIT License. See the LICENSE file for more information
