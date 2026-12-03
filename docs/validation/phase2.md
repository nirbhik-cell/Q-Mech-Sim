# Phase 2 validation report: harmonic oscillator

This report compares the computed harmonic oscillator with its exact solution, then looks at the uncertainty relation and at how the quantum particle differs from a classical one.

Numbers come from `scripts/oscillator_study.py` and the test suite, in dimensionless units ($\hbar=m=\omega=1$, so $\ell=1$ and $E_n=n+\tfrac12$). Grid: box $[-10\ell,10\ell]$, $N=2000$ interior points, $h=0.01$. Raw data is in `results/data/oscillator_study.json`.

## Eigenfunctions and levels

![Oscillator eigenfunctions, numerical against Hermite solution](../../results/figures/oscillator_eigenfunctions.png)

![Potential, levels and wavefunctions](../../results/figures/oscillator_levels.png)

![Probability densities](../../results/figures/oscillator_probability.png)

Unlike the infinite well, the numerical eigenfunctions are not exactly the analytic ones. The largest deviation is $2.9\times10^{-6}$ for $n=0$ rising to $6.6\times10^{-5}$ for $n=5$, i.e. $O(h^2)$.

## Energies

| $n$ | numerical | exact $n+\frac12$ | relative error | gap to next level |
|---|---|---|---|---|
| 0 | 0.499997 | 0.5 | $6.24\times10^{-6}$ | 0.999988 |
| 1 | 1.499984 | 1.5 | $1.04\times10^{-5}$ | 0.999975 |
| 2 | 2.499959 | 2.5 | $1.62\times10^{-5}$ | 0.999963 |
| 3 | 3.499922 | 3.5 | $2.23\times10^{-5}$ | 0.999950 |
| 4 | 4.499872 | 4.5 | $2.84\times10^{-5}$ | 0.999938 |
| 5 | 5.499810 | 5.5 | $3.46\times10^{-5}$ | |

The errors match the first-order prediction $h^2(2n^2+2n+1)/(32(n+\frac12))$ from the theory page: $6.2,10.4,16.2,22.3,28.4,34.7\times10^{-6}$ for $n=0\dots5$ at $h=0.00999$. The levels form an equally spaced ladder with gap $\hbar\omega$ to $10^{-4}$, and $E_0=\hbar\omega/2$ is the zero-point energy.

![Numerical against analytical energies](../../results/figures/oscillator_energy_comparison.png)

## Convergence

Seven grids from $N=100$ to $N=6400$ ($h/\ell=0.198$ to $0.0031$):

| level | 0 | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|
| observed order | 2.0005 | 2.0008 | 2.0012 | 2.0017 | 2.0021 |

![Error against grid spacing](../../results/figures/oscillator_convergence.png)

## Uncertainty relation

| $n$ | $\Delta x\Delta p/(\hbar/2)$ numerical | exact $2n+1$ |
|---|---|---|
| 0 | 0.99999 | 1 |
| 1 | 2.99997 | 3 |
| 2 | 4.99992 | 5 |
| 3 | 6.99984 | 7 |
| 4 | 8.99974 | 9 |
| 5 | 10.99962 | 11 |

The ground state saturates the Heisenberg bound, as a Gaussian must. $\Delta x=\Delta p=1/\sqrt2$ to $10^{-4}$.

![Uncertainty product against n](../../results/figures/oscillator_uncertainty.png)

## Classical against quantum

![Quantum and classical densities for n = 0, 1, 5, 20](../../results/figures/oscillator_classical.png)

Probability of finding the particle outside the classical turning points $|x|>A_n$ (box $14\ell$, $N=4000$):

| $n$ | 0 | 1 | 2 | 5 | 10 | 20 | 40 |
|---|---|---|---|---|---|---|---|
| forbidden probability | 0.1573 | 0.1116 | 0.0951 | 0.0740 | 0.0601 | 0.0484 | 0.0386 |

The ground-state value equals $\operatorname{erfc}(1)=0.1573$ to $10^{-4}$. The decline is slow, about $n^{-1/3}$ (0.0601 to 0.0386 over a factor 4 in $n$ against $4^{-1/3}=0.63$ predicted; observed ratio 0.64). The coarse-grained density at $n=30$ agrees with the classical density to within 8% away from the turning points (test `test_coarse_grained_quantum_density_approaches_classical`).

## Physical checks

| check | result | test |
|---|---|---|
| Hermite recurrence against `scipy.special.eval_hermite`, $n\le8$ | $<10^{-12}$ | `test_recurrence_matches_hermite_polynomial_formula` |
| analytic states orthonormal | $<10^{-10}$ | `test_analytic_states_orthonormal` |
| numerical states orthonormal | $<10^{-10}$ | `test_orthonormality_and_normalisation` |
| parity $\psi_n(-x)=(-1)^n\psi_n(x)$ | $<10^{-8}$ | `test_parity_of_eigenfunctions` |
| $\langle x\rangle=\langle p\rangle=0$ | $<10^{-9}$ | `test_mean_position_and_momentum_vanish` |
| virial $\langle V\rangle=E_n/2$, $n\le7$ | $10^{-4}$ relative | `test_virial_theorem_kinetic_equals_potential` |
| $\langle H\rangle=E_n$ | $10^{-9}$ relative | `test_energy_expectation_equals_eigenvalue` |
| leading error coefficient $h^2(2n^2+2n+1)/(32(n+\frac12))$, $n\le5$ | 2% | `test_error_coefficient_all_levels` |
| box truncation: $a=10\ell$ vs $1.5\ell$ | $E_0=0.5$ vs $>0.6$ | `test_box_truncation_is_negligible_but_visible_when_box_is_small` |
| forbidden probability falls with $n$, $P_0=\operatorname{erfc}(1)$ | yes | `test_correspondence_principle_forbidden_probability_falls_with_n` |
| SI: $\omega=10^{15}\,\mathrm{s^{-1}}$, electron | $E_0=0.3291$ eV, gap $0.6582$ eV, $\ell=0.340$ nm | `test_si_units_electron_at_1e15_rad_per_s` |

## Known limitations

- Truncating at $\pm10\ell$ is exact in practice for the lowest 30 levels, but higher levels would need a wider box. The code does not warn about this; check the turning point $\ell\sqrt{2n+1}$ against the box.
- The relative error grows roughly linearly with $n$ at fixed $h$ (see the formula above), so higher levels need finer grids. At $h=0.01$ the $n=20$ level would be off by about $1.3\times10^{-4}$.
- The classical comparison uses a single classical energy $E_n$ and ignores the quantum energy spread.
- The forbidden probabilities for $n\ge20$ rely on the grid resolving the Airy-like tails near the turning point; the table values have not been cross-checked against an independent exact formula beyond $n=0,1$.
