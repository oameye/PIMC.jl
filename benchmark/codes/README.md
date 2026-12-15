# Cross-Code Validation and Efficiency Comparison (#14)

Reproducible driver and recorded results comparing `PIMC.jl` against two independent
continuous-space worm PIMC implementations:

- [`droyktton/worm-pimc`](https://github.com/droyktton/worm-pimc) (C++, primitive action)
- [`DelMaestroGroup/pimc`](https://github.com/DelMaestroGroup/pimc) (C++, run with `--action primitive`)

All three codes sample the same finite-$M$ primitive path-integral partition function at equal
$N$ (or $\mu$), $M$, $\beta$, $L$, $\lambda$, and pair interaction, so thermodynamic observables
must agree within combined statistical errors unless an explicit action or estimator difference
accounts for the offset.

## Driver

`benchmark/codes/pimcjl.jl` runs any of three shared workloads (`trap`, `free_box`, `helium`):

```bash
# 2D interacting harmonic trap (grand canonical)
julia --project=. benchmark/codes/pimcjl.jl trap \
    beta=1 M=24 mu=-0.3 omega=1 kappa=0.3 L=16 dim=2 lambda=0.5 \
    steps=20000000 therm=200000 seed=11

# 3D ideal Bose gas in a periodic cube (grand canonical)
julia --project=. benchmark/codes/pimcjl.jl free_box \
    beta=2 M=24 mu=-0.1 L=3 dim=3 lambda=0.5 \
    steps=20000000 therm=200000 seed=11

# Bulk 3D liquid He-4 (HFDHE2 Aziz potential, primitive action, canonical)
julia --project=. benchmark/codes/pimcjl.jl helium \
    N=64 n=0.02198 beta=0.5 M=50 action=primitive \
    steps=60000000 therm=1000000 seed=1

# Bulk 3D liquid He-4 with full minimum-image cube cutoff (rc = sqrt(3)*L/2)
julia --project=. benchmark/codes/pimcjl.jl helium \
    N=16 n=0.02198 beta=0.5 M=50 rc=7.7906 action=primitive \
    steps=30000000 therm=500000 seed=1
```

Matching external invocations:

```bash
# worm-pimc: 2D interacting harmonic trap
./worm_pimc_2d P=24 beta=1 mu=-0.3 omega=1 kappa=0.3 C=1e-3 Lmax=8 Lbox=16 \
    steps=5e7 therm=2e6 blocks=40 seed=11

# worm-pimc: 3D periodic ideal Bose gas
./worm_pimc_3d pbc=1 omega=0 P=24 beta=2 mu=-0.1 Lbox=3 C=1e-3 Lmax=8 \
    steps=5e7 therm=2e6 blocks=40 seed=11

# DelMaestroGroup/pimc: bulk He-4 canonical (N = 16 or 64, RC = (N/0.02198)^(1/3)/2)
./pimc.e -T 2 -N 64 -n 0.02198 -t 0.01 -I aziz -X free -l $RC \
    --action primitive -M 8 -C 1.0 --relax -E 5000 --bin_size 10 -S 1000 -p 7 \
    --canonical --window 1
```

## Results

### 1. 2D interacting harmonic trap (`worm-pimc` vs `PIMC.jl`)

$\beta = 1$, $M = 24$, $\mu = -0.3$, $\omega = 1$, $\kappa = 0.3$, $L = 16$, $\lambda = 0.5$.
Cycle fractions are the fraction of particles in permutation cycles of length $k$
($n_k / \langle N \rangle$ for `worm-pimc`).

| Observable | `PIMC.jl` | `worm-pimc` | Pull |
|---|---:|---:|---:|
| $E$ | $1.2755 \pm 0.0102$ | $1.2740 \pm 0.0132$ | $+0.09\sigma$ |
| $\langle N \rangle$ | $0.6123 \pm 0.0021$ | $0.6083 \pm 0.0047$ | $+0.79\sigma$ |
| Exchange fraction ($k \ge 2$) | $0.1216 \pm 0.0016$ | $0.1184 \pm 0.0025$ | $+1.07\sigma$ |
| Cycle fractions $k = 1..4$ | `0.8784, 0.1038, 0.0155, 0.0018` | `0.8816, 0.1002, 0.0164, 0.0017` | $< 1\sigma$ |
| Production wall time (1 core) | `5.66 s` ($2\times 10^7$ steps) | `8.85 s` ($5\times 10^7$ steps) | |

### 2. 3D periodic ideal Bose gas (`worm-pimc` vs `PIMC.jl`)

$\beta = 2$, $M = 24$, $\mu = -0.1$, $L = 3$, $\lambda = 0.5$. Both codes sum periodic images
in the multi-link propagators and thermodynamic energy estimator.

| Observable | `PIMC.jl` | `worm-pimc` | Pull |
|---|---:|---:|---:|
| $E$ | $0.1196 \pm 0.0269$ | $0.1415 \pm 0.0372$ | $-0.48\sigma$ |
| $\langle N \rangle$ | $4.463 \pm 0.096$ | $4.517 \pm 0.061$ | $-0.48\sigma$ |
| $\rho_s / \rho$ | $0.9608 \pm 0.0044$ | $0.9680 \pm 0.0073$ | $-0.84\sigma$ |
| Exchange fraction ($k \ge 2$) | $0.8010 \pm 0.0039$ | $0.8055 \pm 0.0030$ | $-0.92\sigma$ |
| Cycle fractions $k = 1..6$ | `0.1990, 0.1482, 0.1220, 0.1000, 0.0806, 0.0665` | `0.1945, 0.1470, 0.1213, 0.0967, 0.0797, 0.0673` | $< 1\sigma$ |
| Production wall time (1 core) | `9.51 s` ($2\times 10^7$ steps) | `28.66 s` ($5\times 10^7$ steps) | |

### 3. Bulk 3D liquid $^4$He (HFDHE2 Aziz, primitive action, $T = 2\,\text{K}$, $\tau = 0.01\,\text{K}^{-1}$)

Density $n = 0.02198\,\text{\AA}^{-3}$, $\beta = 0.5\,\text{K}^{-1}$, $M = 50$,
$\lambda = 6.0596\,\text{K}\cdot\text{\AA}^2$. Efficiency is
$\kappa = (\sigma_E^2 t_{\text{prod}})^{-1}$ in $10^{-4}\,\text{K}^{-2}\text{s}^{-1}$ on one
Intel Xeon Gold 6248 (Cascade Lake) core.

| Case | Code | $E$ (K) | $\langle N \rangle$ | $t_{\text{prod}}$ (s) | $\kappa$ ($10^{-4}$) | Notes |
|---|---|---:|---:|---:|---:|---|
| $N = 16$, canonical | `PIMC.jl` ($r_c = L/2$) | $-62.05 \pm 0.85$ | $16$ | 175.4 | `78.0` | Matches `worm-pimc` ($-61.52 \pm 0.65$ K, $0.50\sigma$) |
| $N = 16$, canonical | `PIMC.jl` ($r_c = \sqrt{3}L/2$) | $-94.85 \pm 0.85$ | $16$ | 180.6 | `77.2` | Full minimum-image cube |
| $N = 16$, canonical | `DelMaestro` (minus tail) | $-95.6 \pm 1.6$ | $16$ | 131.0 | | Raw $-185.0 \pm 1.6$ K minus $-89.4$ K tail; matches full-cube `PIMC.jl` at $0.41\sigma$ |
| $N = 64$, canonical | `PIMC.jl` ($r_c = L/2$) | $-495.25 \pm 2.50$ | $64$ | 846.2 | `1.89` | Plus $-84.58$ K tail and $-33.86$ K cube corners $= -613.68 \pm 2.50$ K ($0.03\sigma$ vs DelMaestro) |
| $N = 64$, canonical | `DelMaestro` (`--window 1`) | $-613.8 \pm 3.9$ | $64$ | 10779 | `0.064` | `PIMC.jl` ahead by $29.5\times$ in efficiency |
| $N = 64$, grand canonical ($\mu = 0$) | `PIMC.jl` ($r_c = L/2$) | $-596.1 \pm 2.4$ | $78.02 \pm 0.13$ | 6144 | `0.29` | Two $10^8$-step runs; matches `worm-pimc` within $1.7\sigma$ |
| $N = 64$, grand canonical ($\mu = 0$) | `worm-pimc` ($r_c = L/2$) | $-601.2 \pm 1.8$ | $78.4$ | 12142 | `0.27` | |
| $N = 64$, grand canonical ($\mu = 0$) | `DelMaestro` (`-u 0`) | $-781.4 \pm 10.6$ | $79.55 \pm 0.17$ | 526 | `0.22` | Includes tail + cube-corner double count; higher $\langle N \rangle$ from attractive corners |

### Resolution of the DelMaestro primitive Aziz $-34\,\text{K}$ offset

In `DelMaestroGroup/pimc`, the move lookup table truncates the pair potential at $r_c = L/2$
(`src/lookuptable.cpp:504`), but the primitive energy estimator `ActionBase::potential(int slice)`
(`src/action.cpp:477`) calls `AzizPotential::V` (`include/potential.h:989`) directly over all
minimum-image pairs in the periodic cube ($r \le \sqrt{3} L / 2$) without applying the $r_c = L/2$
cutoff. In addition, `EnergyEstimator::accumulate` (`src/estimator.cpp:949`) adds the spherical
tail correction `tailV` integrated over $r > L/2$ (`src/potential.cpp:1871`), which double-counts
the cube-corner region $L/2 < r \le \sqrt{3} L / 2$.

Integrating the Aziz potential over the cube corners at uniform density $n = 0.02198\,\text{\AA}^{-3}$
gives:

- $N = 16$ ($L = 8.9957\,\text{\AA}$): spherical tail ($r > L/2$) $= -89.28\,\text{K}$, cube corners
  ($L/2 < r \le \sqrt{3}L/2$) $= -34.64\,\text{K}$. Running `PIMC.jl` with the full-cube cutoff
  ($r_c = \sqrt{3}L/2$) shifts $E$ from $-62.05 \pm 0.85\,\text{K}$ to $-94.85 \pm 0.85\,\text{K}$,
  matching DelMaestro without tail ($-95.6 \pm 1.6\,\text{K}$) at $0.41\sigma$.
- $N = 64$ ($L = 14.2798\,\text{\AA}$): spherical tail $= -84.58\,\text{K}$, cube corners
  $= -33.86\,\text{K}$. Adding both to `PIMC.jl`'s spherical-cutoff energy ($-495.25 \pm 2.50\,\text{K}$)
  gives $-613.68 \pm 2.50\,\text{K}$, matching DelMaestro's $-613.8 \pm 3.9\,\text{K}$ at $0.03\sigma$.
