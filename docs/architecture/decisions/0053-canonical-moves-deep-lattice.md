# 0053: The canonical moves are exact but not ergodic in practice on deep lattices

Status: accepted; the move sets of the guard amended by ADR 0048

## Context

On the ring lattice of the thesis (`lattice_angles(25)`, depth V₀ = 10 E_r, contact coupling g = 2, box L = 20 = 4 periods with N = 31 atoms on its 32 sites, β = 5, M = 40, `TakahashiImada`, λ = 1/π²) the canonical set (`canonical_moves`) gave a site share 0.893(7) and E/N = -2.765(18), the worm set (`worm_moves`) 0.9341(4) and -2.869(1), and the canonical seeds scattered beyond their errors. At V₀ = 4 and 6 the two sets agree. A biased move and an exact but slow one look alike on one run, so correctness was settled first, on systems with an exact or converged reference, and the slow degree of freedom identified afterwards.

Throughout, the site share is the fraction of beads within 0.4 of a site, a defect is an atom whose worldline centroid lies 0.8 or more from every site or a site holding two centroids, and τ is the integrated autocorrelation time of a series of snapshots taken every 10⁵ steps (every 5·10⁴ at V₀ = 6), in steps. The scripts are not part of the repository; every chain uses the public API. The chains of the thesis system (31 contact-interacting atoms) ran before #117 changed the `Displace` acceptance within a shifted cycle; for this system that change is at the level of rounding and leaves the conclusions unaffected.

## Correctness

**One particle, exact reference.** One cell of the lattice (L = 5, two sites), N = 1, V₀ = 10, β = 5, M = 40, `TakahashiImada`. The transfer matrix (test helper `action_transfer_matrix`, grids of 60 and 80 points per axis) gives E = -2.87303. Chains of 4·10⁶ steps after 2·10⁵ of thermalisation, mean over seeds with the combined error:

| set | seeds | E | pull |
|---|---|---|---|
| `canonical_moves` | 24 | -2.8721(11) | 0.9 |
| `worm_moves` | 16 | -2.8749(17) | -1.1 |
| `Displace` at weight 20, `Reshape` at 1 | 8 | -2.8722(54) | 0.2 |
| `Reshape` at weight 20, `Displace` at 0.05 | 8 | -2.8730(13) | 0.0 |

The site shares of the canonical and the worm chains agree with each other, 0.96295(23) and 0.96284(11). Both lie above the share of the bead density of the transfer matrix, 0.96242, by the same amount because `Density` bins a bead at x + (τ²λ/6)∇V(x) under this action; that shift moves the exact share to between 0.9626 and 0.9629 (binning the shifted grid points of 120 and 80 points per axis).

**Three ideal bosons, exact reference.** The same cell with N = 3 and no interaction: exact E/N = -2.87315 and exchange fraction 0.4999 from the cycle partition functions. Chains of 2·10⁶ steps give E/N = -2.8740(5) with `canonical_moves` (96 chains, pull -1.6) and -2.8707(18) with `Permute` at weight 20 (48 chains, pull 1.4); `worm_moves`, `Displace` and `Reshape` at weight 20 agree within 1.4 errors of their six chains each. The exchange fraction, however, is either 1/3 or 2/3 in every chain: the three atoms sit as 2 + 1 or 3 + 0 on the two sites, and the permutations of k atoms in one deep well are uniform, so those are the exact values of the two occupations, and 1/2 their equal-weight mean. Within the occupation it reached, each move samples the exact distribution; none of them changes the occupation (one worm chain of the 30 short ones changed it once).

**The thesis system, canonical chains started in equilibrium.** Chains thermalised with `worm_moves` for 2·10⁶ steps and continued with `canonical_moves` for 10⁸. The one that started without a defect kept none for the whole run: E/N = -2.8726(11), site share 0.9336(5). The three that inherited one or two defects removed them after 1.4·10⁷, 7.1·10⁷ and more than 9.8·10⁷ steps, and the first two then gave E/N = -2.8748(9) and -2.8718(17); the third relaxed less than 2·10⁶ steps before the end of the run and gives no estimate. Six canonical chains from the random start of `System` were free of defects after 2.5·10⁷, 4.7·10⁷, 6.9·10⁷, 7.5·10⁷ and 9.4·10⁷ steps (one not within 10⁸) and afterwards gave E/N between -2.8737(8) and -2.8775(57) and site shares 0.9317 to 0.9344, the values of the worm chains over their own defect-free stretches (-2.8727(23), 0.9323(10)).

**Exact, not ergodic.** No move violates detailed balance: every chain agrees with the reference of the configurations it can reach, and one particle and three ideal bosons reproduce the exact finite-M energy. That is stationarity, not ergodicity. A relaxed canonical chain of the thesis system sits at E/N = -2.873 to -2.877, against -2.869(1) for the worm set over all its snapshots, because it does not create the thermal defects present in equilibrium (next section). The canonical set is therefore not ergodic in practice on this lattice: its results are biased for any run of affordable length, whether it starts from a random configuration or from a relaxed one, and the bias of a relaxed chain (0.004 to 0.008 in E/N) is many times its error.

## The slow degree of freedom

**Which sites the worldlines occupy.** An atom on a site of the V₀ = 10 lattice is held in a narrow well, and the nearest other site is P/√2 = 3.5 away across a barrier. None of the canonical moves carries a worldline across:

- `Displace` tunes its step towards 40 to 60 % acceptance, which at this depth is 0.06 to 0.09, the width of the well.
- `Reshape` regrows a window of at most its tuned length (3 to 6 links here) between two fixed end beads, so the worldline cannot leave the well piece by piece without passing through configurations with part of it on the barrier.
- `Permute` exchanges the tails of worldlines that already end close together; it joins atoms on one site and moves none to another.

**One particle hopping between the two sites of a cell** (L = 5, N = 1, β = 5, M = 40, 4·10⁶ steps, two seeds each; steps per hop):

| V₀ | `canonical_moves` | `worm_moves` | canonical + `Displace(L/2)` |
|---|---|---|---|
| 4 | 460 to 490 | 620 to 760 | 280 to 290 |
| 6 | 1.1·10⁴ to 1.8·10⁴ | 5.0·10³ to 5.4·10³ | 1.3·10³ |
| 10 | no hop | no hop, and 2 hops | 2.7·10⁴ to 3.3·10⁴ |

The last column adds, after thermalisation, a `Displace` at weight 1 whose step is half the box and is not tuned (`measure!` freezes sizes). Its jump lands the whole worldline in a well of the same depth often enough to make the hop 100 times more frequent than any other move does at V₀ = 10.

**The thesis system.** After a random start, the canonical chain of 31 atoms is left by thermalisation with 2 to 3 doubly occupied sites (whose atoms exchange, exchange fraction 0.03 to 0.11 against 0.001 in equilibrium) and 4 to 8 atoms off the sites. Each must reach the empty site, which takes a site-to-site move. With 10⁸ steps (6 chains):

| set | site share | E/N | τ of the site share | τ of E/N | snapshots with a defect |
|---|---|---|---|---|---|
| `canonical_moves` | 0.869 to 0.914, first quarter 0.79 to 0.86 | -2.711 to -2.826 | above 6·10⁶ (drift) | above 6·10⁶ | 25 to 100 % |
| `worm_moves` (4 chains) | 0.930 to 0.933 | -2.867 to -2.872 | 0.8·10⁵ to 1.8·10⁵ | 1.0·10⁵ to 1.8·10⁵ | 5 to 10 % |
| canonical + `Displace(L/2)` (4 chains) | 0.929 to 0.931 | -2.862 to -2.868 | 0.9·10⁵ to 1.3·10⁵ | 0.9·10⁵ to 1.7·10⁵ | 8 to 15 % |

The long `Displace` is accepted once in 1000 attempts and still matches the worm set. The last column also shows what the canonical chains miss in equilibrium: thermal defects (an atom off its site for a while) are present in 5 to 15 % of the snapshots of the two ergodic sets and in none of a canonical chain that has relaxed, since it creates a defect no faster than it removes one. This is why a relaxed canonical chain sits at E/N = -2.873 to -2.877 against -2.869 for the worm set. For n = 65 (L = 2√65, N = 13) one canonical chain drifts from -2.021 in its first quarter to -2.088 in its last (τ above 10⁶), the long `Displace` gives -2.0865(9) with τ = 4.6·10⁴, and the worm set -2.0889(4).

At V₀ = 6 (n = 25, 2·10⁷ steps, two chains each) all three sets agree (E/N between -0.883 and -0.898, site shares 0.54 to 0.56), with τ of the site share 1.1·10⁵ to 2.3·10⁵ for the canonical set, 3.2·10⁴ for the worm set and 3.0·10⁴ to 3.7·10⁴ with the long `Displace` (accepted 12 % of the time). The canonical set is four to seven times slower there and unusable at V₀ = 10, where the time to relax one defect (10⁷ to 10⁸ steps) exceeds a run.

**What the thesis shows at V₀ = 10.** Its scripts (tag `thesis-snapshot`, `examples/2d_canonical.jl`) used canonical moves only (a centre-of-mass move of single worldlines with a step tuned between 0.1 and half the box, and reshape windows) on N = 20, M = 200, with 10⁶ thermalisation steps and about 10⁶ measured steps from positions uniform in the box. Canonical chains of that length here (10⁶ + 10⁶ steps, M = 40, 4 seeds) have a site share of 0.63 to 0.76 against 0.934 in equilibrium, 2 to 3 doubly occupied sites, 4 to 8 atoms off the sites, and E/N between -2.15 and -2.47 against -2.87. The V₀ = 10 panels of the thesis are therefore snapshots of the relaxation from the initial positions, not equilibrium densities: their qualitative statement, that the atoms sit on the peaks, holds, but the density between and around the sites is about four times its equilibrium value. At V₀ = 4 and 6 the same chain length is long against τ, and those panels are unaffected.

## Decision

- `canonical_moves` keeps its composition and sizes, and its docstring states the limitation: in a lattice whose wells are deep against the temperature it is exact but not ergodic in practice, since it does not change the occupation of the wells within a run, and even a relaxed chain misses the thermal defects. It recommends no move set in general: it states that `worm_moves` relaxed the occupation of the 31-atom thesis system with τ of about 10⁵ steps, and that they do not move a single particle between deep wells either (0 to 2 hops in 4·10⁶ steps).
- The one-particle scenario test gains the deep ring lattice at low temperature (V₀ = 10, β = 5, L = 5, N = 1) at M = 20 with the primitive action, whose energy both sets must reproduce from the transfer matrix (grid of 60 points, computed once). Each set runs 8 independent chains (seeds 1 to 8) of 3·10⁶ steps after 2·10⁴ of thermalisation, measured every 20 steps; the error of their mean is 0.0018 for the canonical and 0.0022 for the worm set, and the guard costs about 11 s on one thread (next section). It guards the correctness half of this record and not ergodicity: the density is not compared, since neither set moves the particle between the two sites within the run. ADR 0048 replaces the default sets of the guard by sets in which `Displace` makes half of the attempts, with chains of 8·10⁵ (canonical) and 1.2·10⁶ (worm) steps.

## The guard

The guard must detect a stationarity bias of a move in a deep well at low cost. Its error per unit of run time is set by the energy estimator, whose variance grows with M at fixed β, and by the autocorrelation time of the energy (about 200 steps, from the long worldline modes that short `Reshape` windows relax slowly); thermalisation is under 5 % of the cost. Local time on one thread for an error of 0.001 of the mean energy of one set (extrapolated from 4 chains of 10⁶ steps, uncertain by about 30 %), and the convergence of the transfer matrix:

| system (V₀ = 10, L = 5) | `canonical_moves` | `worm_moves` | reference |
|---|---|---|---|
| β = 5, M = 40, `TakahashiImada` (the former guard) | 48 s | 64 s | 4 s per call, converged at 60 points |
| β = 5, M = 20, `TakahashiImada` | 27 s | 32 s | off by 0.0015 at 60 points; 80 points take about 6 s |
| β = 5, M = 10, `TakahashiImada` | | | changes by 0.34 from 60 to 80 points |
| β = 2.5, M = 10, `TakahashiImada` | 260 s | 78 s | |
| β = 5, M = 20, `Primitive` (adopted) | 18 s | 20 s | 1.8 s, converged to 3·10⁻⁵ |
| β = 5, M = 10, `Primitive` | 21 s | 25 s | changes by 0.11 from 40 to 60 points |

A higher temperature mixes excited states into the energy and raises its variance, a larger τ needs a finer grid for the Takahashi-Imada reference, and measuring every 10 to 100 steps changes the cost by less than 30 %. The moves and their acceptances are the same for both actions, which differ only in the bead potential, so the primitive action loses no coverage of the moves; the Takahashi-Imada action has its own scenario test.

Power was measured by mutation: one deliberate defect in one acceptance, 32 chains of 10⁷ steps for each mutant and set (errors 0.0004 to 0.0008), shift of the energy against the unmodified code:

| mutation | M = 40, `TakahashiImada`: canonical, worm | M = 20, `Primitive`: canonical, worm |
|---|---|---|
| `Displace` omits bead M from its acceptance | +0.0035, +0.0040 | +0.0167(5), +0.0046(6) |
| `Displace` multiplies its log ratio by 0.9 | +0.014, +0.011 | +0.0192(5), +0.0038(6) |
| `Reshape` omits the last interior bead | +0.25, +0.14 | +1.5, +1.1 |
| opening a worm omits one removed bead | worm +0.043 | worm +0.24 |
| receding the head omits one removed bead | worm +0.011 | worm +0.071 |

The `Displace` rows at M = 20 were measured again for ADR 0048, with the window moves at the weight max(1, M/4) = 5 given explicitly and the `Displace` acceptance of this record: 32 chains of 10⁷ steps per mutant and set (seeds 101 to 132), 2·10⁴ steps of thermalisation, measured every 20 steps, the shift taken against the transfer matrix. The canonical shift of the omitted bead reproduces the first measurement (+0.017); the first measurement's +0.024 for the canonical scaled ratio and +0.015 and +0.021 for the worm set do not reproduce, and the table gives the second measurement. The other entries were not measured again.

The adopted guard sees the weakest mutation at 9.5 errors with the canonical set (error 0.00176 on its seeds), where the former guard saw it at 2.7 at five times the cost. With the worm set (error 0.00219) it sees the scaled ratio at 1.7 errors and the omitted bead at 2.1, and its pulls on its own seeds were 1.7 and 3.2, so the worm half of the guard detected neither `Displace` mutant; the former guard saw the weakest at 2.2. With the canonical set, a mutation that drops one bead weighs one bead in M, so its shift grows as M falls; a uniform factor grows less. An abstract shift of 0.004 (the size of the non-ergodicity bias above) is 2.2 and 1.8 errors of the adopted guard, against 3.1 and 2.2 of the former; reaching four errors for it takes an error of 0.001, about 40 s for the two sets at the cheapest setting measured.

Not adopted for the guard: chains drawn from the exact distribution (the public interface does not set positions, and thermalisation is not the cost); a `Displace`-dominated chain (an error of 0.001 costs 1100 s, since `Displace` barely changes the kinetic energy; the second reason given here, that the mixed sets show the `Displace` mutants at six errors or more, holds for the canonical set only, and ADR 0048 gives `Displace` half of the attempts in both sets of the guard); a `Reshape`-dominated chain (15 s per 0.001 at M = 20, but blind to the `Displace` mutants, +0.001); the density or a site share as a second observable (under `TakahashiImada` `Density` bins shifted beads, whose exact bin weights the grid does not resolve, and a bead density narrower than the grid spacing makes bin integrals of the reference inaccurate inside a well).
- The ring-lattice examples sample with `worm_moves` (as #123 already does).

## Not adopted

- **A long-range `Displace` in `canonical_moves`.** It is the canonical move that decorrelates the occupation (100 times more hops than any other at V₀ = 10, the worm-set τ on the thesis system, four times shorter τ at V₀ = 6), but `thermalise!` tunes every `Displace` towards 40 to 60 % acceptance, which shrinks it to the well width. Keeping one untuned needs a change to the tuning contract of `Displace` (or a separate move), and its weight against the other moves is the question of issue #10. The measured candidate (τ about 100 times shorter at V₀ = 10 and 4 times at V₀ = 6, about 5 % more time per step) is recorded in a comment on #10 (https://github.com/QuantumEngineeredSystems/PathIntegralMonteCarlo.jl/issues/10#issuecomment-7408271008) rather than decided here.
- **Different default weights for the canonical set.** No weight makes a tuned `Displace` or a `Reshape` window cross a barrier of 10 E_r over 3.5 sites; weights only rescale the rates measured above. Raising the window moves further lowers the share of `Displace`, the only canonical move that moves a whole worldline.
- **Worm moves as the only default.** The canonical set is exact, cheaper per step, and as fast as the worm set where the wells are shallow (V₀ = 4); removing it is out of scope.
- **A warning at run time.** Detecting a frozen occupation needs a lattice-specific measure, and printing breaks trimming.

## Consequences

- The PR #123 statement "slow mixing, not a bias" holds for the moves, which are exact, but not for the results of canonical runs on the deep lattice: the occupation of the sites relaxes only through site-to-site moves of whole worldlines, which the canonical set does not make, so finite canonical runs are biased there, relaxed or not.
- Comparisons of move sets on deep lattices, including the weight benchmarks of issue #10, must start from a random configuration and measure the relaxation of the occupation (site share or defect count), not the energy error of a short run from a relaxed start, which cannot see this.
