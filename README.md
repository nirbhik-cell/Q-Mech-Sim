# Quantum Mechanics Simulations

**Numerical experiments in one-particle quantum mechanics, spin and open systems.**

$$\begin{gathered}\hat H\psi=E\psi,\qquad \hat H=-\frac{\hbar^2}{2m}\frac{d^2}{dx^2}+V(x)\\[6pt] \longrightarrow\;H_{ij}=-\frac{\hbar^2}{2m}\frac{\delta_{i+1,j}-2\delta_{ij}+\delta_{i-1,j}}{h^2}+V_i\delta_{ij}\end{gathered}$$

<picture><source media="(prefers-color-scheme: dark)" srcset="results/figures/infinite_well_levels-dark.png"><img src="results/figures/infinite_well_levels.png" alt="Infinite square well: energy levels and wavefunctions"></picture>

I am a BS-MS physics student. I started this to understand my quantum mechanics course, and related topics, in a more graphical and visual way. For each topic I write down the theory, derive a numerical method, implement it in Python, plot what comes out and compare it with an analytical result where one exists.

It is ongoing work. The notes record how accurate the results are and where the methods fail, and there is plenty left to extend.

## What is in here

**Infinite square well.** The starting point, because everything is known exactly: $E_n=n^2\pi^2\hbar^2/2mL^2$. I replace $\psi''$ by a three point difference and solve the resulting sparse matrix. The energy error follows $(n\pi h/L)^2/12$, so it is second order in the grid spacing $h$ and worse for higher levels. ([results](docs/results/infinite_well.md))

**Harmonic oscillator.** The same method with $V=\tfrac12m\omega^2x^2$. Besides the evenly spaced levels, it is a good place to compare quantum and classical probability densities. ([results](docs/results/harmonic_oscillator.md))

<picture><source media="(prefers-color-scheme: dark)" srcset="results/figures/oscillator_classical-dark.png"><img src="results/figures/oscillator_classical.png" alt="Quantum and classical oscillator densities"></picture>

**Finite square well.** The wavefunction leaks into the walls and there are only a few bound states. The matrix results are compared with the roots of the matching conditions. States very close to the top of the well need a much larger box, and the solver warns about this. ([results](docs/results/finite_well.md))

<picture><source media="(prefers-color-scheme: dark)" srcset="results/figures/finite_well_graphical-dark.png"><img src="results/figures/finite_well_graphical.png" alt="Graphical solution of the matching conditions"></picture>

**Tunnelling.** Transmission through one barrier, two barriers and a row of them, using transfer matrices and a grid method with open ends. The double barrier becomes fully transparent near the levels of the corresponding well. For wave packets hitting barriers, see my earlier project, [TDSE-simulator](https://github.com/nirbhik-cell/TDSE-simulator). ([results](docs/results/tunnelling.md))

<picture><source media="(prefers-color-scheme: dark)" srcset="results/figures/tunnelling_double_barrier-dark.png"><img src="results/figures/tunnelling_double_barrier.png" alt="Double barrier transmission"></picture>

**Time evolution.** Spectral, Crank-Nicolson, split operator and Runge-Kutta methods on the same problems. They differ in what they conserve and in when they become unstable. ([results](docs/results/dynamics.md))

<picture><source media="(prefers-color-scheme: dark)" srcset="results/figures/dynamics_revival-dark.png"><img src="results/figures/dynamics_revival.png" alt="Wave packet revival in the infinite well"></picture>

**Spin 1/2.** Measurement, precession and Rabi oscillations with $2\times2$ matrices and the Bloch sphere. ([results](docs/results/spin.md))

<picture><source media="(prefers-color-scheme: dark)" srcset="results/figures/spin_bloch_larmor-dark.png"><img src="results/figures/spin_bloch_larmor.png" alt="Larmor precession on the Bloch sphere"></picture>

**Density matrices.** Mixed states, noise channels, the Lindblad equation, entanglement and a small model of decoherence. ([results](docs/results/density.md))

<picture><source media="(prefers-color-scheme: dark)" srcset="results/figures/density_central_spin-dark.png"><img src="results/figures/density_central_spin.png" alt="Coherence of a spin coupled to other spins"></picture>

## Interactive demos

Every topic can also be tried in the browser on the project website. Change a quantum number, a width or a time and the graphs follow. The static figures stay on the same pages.

| Topic | Interactive now | Future |
|---|---|---|
| Infinite square well | [any n, exact against grid values](https://nirbhik-cell.github.io/Q-Mech-Sim/infinite-well/) | |
| Harmonic oscillator | [eigenstates against the classical density](https://nirbhik-cell.github.io/Q-Mech-Sim/harmonic-oscillator/) | |
| Finite square well | [depth, width and bound states](https://nirbhik-cell.github.io/Q-Mech-Sim/finite-well/) | |
| Tunnelling | [one to six barriers](https://nirbhik-cell.github.io/Q-Mech-Sim/tunnelling/) | |
| Time evolution | [wave packet revival](https://nirbhik-cell.github.io/Q-Mech-Sim/time-evolution/) | |
| Spin 1/2 | [Rabi oscillations and measurement](https://nirbhik-cell.github.io/Q-Mech-Sim/spin/) | |
| Density matrices | [relaxation and loss of coherence](https://nirbhik-cell.github.io/Q-Mech-Sim/decoherence/) | |

## Installation

You need Python 3.10 or newer.

```text
git clone https://github.com/nirbhik-cell/Q-Mech-Sim
cd Q-Mech-Sim
python -m venv .venv
.venv\Scripts\activate            # Windows
source .venv/bin/activate         # Linux or macOS
pip install -e ".[dev,docs]"
```

The package itself needs only NumPy, SciPy and Matplotlib. The `dev` option adds Jupyter and a few development tools. The `docs` option adds what the website builder needs.

## A first example

```python
from quantum_mechanics.systems import InfiniteSquareWell
from quantum_mechanics.observables import uncertainties

well = InfiniteSquareWell(length=1.0)           # dimensionless units, hbar = m = 1
result = well.solve(n_points=1000, n_states=5)

print(result.energies)                          # ascending, sparse shift-invert solve
print(well.relative_energy_errors(result))      # against n^2 pi^2 / 2
u = uncertainties(result.states[:, 0], result.grid.x, result.grid.spacing)
print(u.product_over_minimum)                   # dx dp / (hbar/2) = 1.136 for n = 1
```

By default the code uses units where $\hbar=m=1$. For physical units pass `units=si()`, for example `InfiniteSquareWell(length=1e-9, units=si())`.

## Running things

There is one notebook per topic in [notebooks/](notebooks/), and they are the easiest way in. Open them with `jupyter lab notebooks/`.

The figures and the numbers behind them come from the scripts, for example `python scripts/tunnelling_study.py`. `generate_figures.py` and `run_convergence.py` cover the infinite well. Output goes to `results/`.

The code is in `quantum_mechanics/`, and [docs/code_layout.md](docs/code_layout.md) explains how it is split up.

## Theory notes

- [Infinite square well](docs/theory/infinite_well.md)
- [Finite differences and eigenvalue solvers](docs/finite_differences.md)
- [Harmonic oscillator](docs/theory/harmonic_oscillator.md)
- [Finite square well](docs/theory/finite_well.md)
- [Tunnelling and scattering](docs/theory/tunnelling.md)
- [Time evolution](docs/theory/dynamics.md)
- [Spin 1/2](docs/theory/spin.md)
- [Density matrices and decoherence](docs/theory/density.md)

## References

- Nirbhik Gupta, *TDSE-simulator*, version 0.2.0 (2026), [source code](https://github.com/nirbhik-cell/TDSE-simulator) and [project page](https://nirbhik-cell.github.io/TDSE-simulator/).
- D. J. Griffiths and D. F. Schroeter, *Introduction to Quantum Mechanics*, 3rd ed., Cambridge University Press (2018).
- R. Shankar, *Principles of Quantum Mechanics*, 2nd ed., Springer (1994).
- R. J. LeVeque, *Finite Difference Methods for Ordinary and Partial Differential Equations*, SIAM (2007).
- W. H. Press et al., *Numerical Recipes*, 3rd ed., Cambridge University Press (2007).
- R. B. Lehoucq, D. C. Sorensen and C. Yang, *ARPACK Users' Guide*, SIAM (1998).

## License

MIT. See [LICENSE](LICENSE).
