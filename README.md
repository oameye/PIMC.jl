# PathIntegralMonteCarlo

[![CI](https://github.com/QuantumEngineeredSystems/PathIntegralMonteCarlo.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/QuantumEngineeredSystems/PathIntegralMonteCarlo.jl/actions/workflows/CI.yml)
[![Quality](https://github.com/QuantumEngineeredSystems/PathIntegralMonteCarlo.jl/actions/workflows/Quality.yml/badge.svg?branch=main)](https://github.com/QuantumEngineeredSystems/PathIntegralMonteCarlo.jl/actions/workflows/Quality.yml)
[![Benchmarks](https://github.com/QuantumEngineeredSystems/PathIntegralMonteCarlo.jl/actions/workflows/BenchmarkTracking.yml/badge.svg?branch=main)](https://quantumengineeredsystems.github.io/PathIntegralMonteCarlo.jl/benchmark/)
[![arXiv](https://img.shields.io/badge/arXiv-2406.03959-b31b1b.svg)](https://arxiv.org/abs/2406.03959)

[![Aqua QA](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)
[![jet](https://img.shields.io/badge/%F0%9F%9B%A9%EF%B8%8F_tested_with-JET.jl-233f9a)](https://github.com/aviatesk/JET.jl)

A Julia package for continuous-space path integral Monte Carlo of bosons at finite temperature. PathIntegralMonteCarlo.jl samples the worldlines of interacting particles in imaginary time, following Ceperley (1995) and the worm algorithm of Boninsegni, Prokof'ev and Svistunov (2006), and estimates thermodynamic and structural properties with error bars that account for autocorrelation.

The package provides:
- Bosons in a periodic box in one, two or three dimensions, in both the `Canonical` and `GrandCanonical` ensembles, with particle exchange sampled through permutation cycles
- External potentials (`HarmonicTrap`, `OpticalLattice`, incoherent `StandingWaves`) and pair interactions (`HarmonicInteraction`, 2D `ContactInteraction`, 1D `LiebLinigerInteraction`, `HardRodInteraction`, `InverseSquareInteraction`, `PairPotentialInteraction` by matrix squaring for `AzizPotential`, `HardCorePotential` and `TabulatedPairPotential`, `PrimitivePairInteraction` with `CutoffMode`, and 3D periodic `EwaldCoulombInteraction` / `EwaldDipolarInteraction`)
- Canonical moves (`Displace`, `MultiTryDisplace`, `EventChainDisplace`, `Reshape`, `Permute`) and worm moves (`OpenClose`, `AdvanceRecede`, `Swap`), each with its detailed or global balance derived in [`docs/derivations.md`](docs/derivations.md)
- Second-order `Primitive` and fourth-order `TakahashiImada` and `Chin` actions, including total-force pair potentials
- Estimators for energy (`ThermodynamicEnergy`, `VirialEnergy`, `CentroidVirialEnergy`), density, pair distance and pair correlation $g(r)$, static structure factor $S(q)$, density imaginary-time correlation function $F(q, \tau)$ (`DensityITCF`), single-particle Green's function and density matrices, permutation cycles, winding number, global and local superfluid fractions (`WindingSuperfluidFraction`, `RotationalSuperfluidFraction`), compressibility and 1D `luttinger_parameter`
- Parallel and HPC execution: seeded `Replicas` on `SerialEx`, `ThreadedEx`, `DistributedEx`, `MPIEx`, GPU `KernelEx` and large-$N$ `CheckerboardEx`; non-reversible `Tempering` and `TemperingBatch`; population annealing (`anneal!`); versioned binary state files (`save_state`, `load_state!`, `pool_state!`, `run_checkpointed!`)
- A Monte Carlo loop that is statically dispatched, allocation-free and compiles under `juliac --trim=safe`
- Tests against exact results at a finite number of beads, so sampling bias is detected independently of the Trotter error
- Extensible for custom potentials, pair potentials, interactions and observables

The code started as a master thesis, [arXiv:2406.03959](https://arxiv.org/abs/2406.03959).

### Installation

PathIntegralMonteCarlo.jl requires Julia 1.13. Install with Julia's package manager:
```julia
pkg> add https://github.com/QuantumEngineeredSystems/PathIntegralMonteCarlo.jl
```

### Usage

```julia
using PathIntegralMonteCarlo

# two bosons in a 2D harmonic trap with a harmonic pair interaction
s = System(HarmonicTrap(1.0), HarmonicInteraction(2.0); N = 2, β = 1.0, τ = 0.1, L = 16.0, seed = 1)

moves = canonical_moves(s)    # or worm_moves(s) for the worm algorithm
obs = (E = ThermodynamicEnergy(s), cycles = PermutationCycles(s), n = Density(s))

thermalise!(s, moves; steps = 20_000)       # tunes the move sizes
measure!(s, moves, obs; steps = 300_000)    # move sizes frozen

estimate(obs.E)         # (; mean, error, effective_samples)
estimate(obs.cycles)    # fraction of particles in exchange cycles
distribution(obs.n)     # (; axis, mean, error): bin centres, number density and its error
```

See the [`examples`](examples) folder for complete scripts, and [`docs/derivations.md`](docs/derivations.md) for the theory behind every move and estimator.

## Citation

If you use PathIntegralMonteCarlo.jl in your work, please cite the thesis it was written for ([`CITATION.bib`](CITATION.bib)):

```bibtex
@misc{Ameye2024PIMC,
    title = {Path Integral Monte Carlo Simulation of Superfluid Ring Lattices},
    author = {Ameye, Orjan},
    year = {2024},
    eprint = {2406.03959},
    archivePrefix = {arXiv},
    primaryClass = {cond-mat.quant-gas},
    doi = {10.48550/arXiv.2406.03959},
    note = {Master thesis}
}
```

## Related packages

- [DelMaestroGroup/pimc](https://github.com/DelMaestroGroup/pimc)
- [QuantumBFS/Pathintegral-QMC.jl](https://github.com/QuantumBFS/Pathintegral-QMC.jl)
- [amaciarey/PathIntegralGroundState](https://github.com/amaciarey/PathIntegralGroundState)

## Contributing

Contributions and suggestions are welcome! Please open issues or pull requests on [GitHub](https://github.com/QuantumEngineeredSystems/PathIntegralMonteCarlo.jl).

## License

This project is licensed under the [MIT License](LICENSE).
