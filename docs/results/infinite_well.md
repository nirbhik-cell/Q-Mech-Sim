# Results: infinite square well

This report shows how closely the computer reproduces the particle in a box, where every answer is known exactly. It covers the wavefunctions, the energies, how the error shrinks as the grid is refined, basic physical checks and speed.

Every number here comes from `scripts/generate_figures.py`, `scripts/run_convergence.py`, run in dimensionless units ($\hbar=m=L=1$). Raw data is in `results/data/`.

## Eigenfunctions and densities

![First five eigenfunctions, numerical against exact](../../results/figures/infinite_well_eigenfunctions.png)

The numerical and exact curves are indistinguishable. There is a reason for this: the eigenvectors of the finite-difference matrix are exactly $\sin(n\pi x_j/L)$, so the largest eigenfunction deviation measured is $\sim10^{-12}$ (rounding), for all five states.

![Probability densities of the first five states](../../results/figures/infinite_well_probability.png)

## Energies

Grid: $N=500$ interior points, $h=1.996\times10^{-3}$.

| $n$ | numerical | exact $n^2\pi^2/2$ | relative error | predicted $(n\pi h)^2/12$ |
|---|---|---|---|---|
| 1 | 4.934786 | 4.934802 | $3.28\times10^{-6}$ | $3.28\times10^{-6}$ |
| 2 | 19.738950 | 19.739209 | $1.31\times10^{-5}$ | $1.31\times10^{-5}$ |
| 3 | 44.411910 | 44.413220 | $2.95\times10^{-5}$ | $2.95\times10^{-5}$ |
| 4 | 78.952696 | 78.956835 | $5.24\times10^{-5}$ | $5.24\times10^{-5}$ |
| 5 | 123.359949 | 123.370055 | $8.19\times10^{-5}$ | $8.19\times10^{-5}$ |

![Numerical against analytical energies](../../results/figures/infinite_well_energy_comparison.png)

![Potential, energy levels and wavefunctions](../../results/figures/infinite_well_levels.png)

Level spacings $(E_{n+1}-E_n)/E_1$ are $3,5,7,9$ to within $2\times10^{-3}$ at $N=1500$.

## Convergence

Nine grids from $N=25$ to $N=6400$. Observed order from a log-log fit of error against $h$:

| level | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| order | 2.0027 | 1.9999 | 1.9995 | 1.9991 | 1.9986 |

The leading error coefficient was checked along with the exponent: $1-E^{(h)}_n/E_n=(n\pi h/L)^2/12$ to 1% at $N=400$.

![Relative error against grid spacing, with fitted slopes](../../results/figures/infinite_well_convergence.png)

![Error against level index at fixed grid](../../results/figures/infinite_well_error_vs_level.png)

At $N=400$ the error of level 40 is $(40\pi h/L)^2/12\approx 0.8\%$ against $5\times10^{-6}$ for the ground state. Resolving high levels needs finer grids.

## Performance

Sparse (ARPACK shift-invert) against dense (LAPACK), five lowest states, wall-clock on this machine:

| $N$ | sparse | dense |
|---|---|---|
| 200 | 0.002 s | 0.010 s |
| 400 | 0.002 s | 0.084 s |
| 800 | 0.003 s | 0.261 s |
| 1600 | 0.007 s | 0.686 s |

Sparse solve time grows about linearly in $N$ (0.0017 s at $N=200$ to 0.084 s at $N=6400$, including SciPy overhead). Dense grows faster than linearly in this range, approaching the $O(N^3)$ regime. Timings are single runs on one machine and are indicative, not benchmarks.

![Solve time against grid size](../../results/figures/infinite_well_cost.png)

## Known limitations

- The infinite well is the best case for finite differences: the eigenvectors are sampled sines, so no cancellation of boundary errors or non-smooth potentials is probed here. The oscillator, finite well and tunnelling reports cover smooth and jumping potentials.
- Error grows as $n^2$, so the quoted accuracies apply to the lowest levels only.
- Only second-order differences are implemented. Higher-order stencils or spectral methods would reach a given accuracy with fewer points.
- Only the lowest few levels are compared; no check of the full spectrum is made.
- Degenerate spectra are not exercised in 1D bound states and are not examined.
