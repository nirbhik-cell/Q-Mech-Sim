# QuantumMechanicsLab

[![tests](https://github.com/nirbhik-cell/Q-Mech-Sim/actions/workflows/ci.yml/badge.svg)](https://github.com/nirbhik-cell/Q-Mech-Sim/actions)

**Quantum mechanics solved numerically, with every result checked against a known answer.**

$$\begin{gathered}\hat H\psi=E\psi,\qquad \hat H=-\frac{\hbar^2}{2m}\frac{d^2}{dx^2}+V(x)\\[6pt] \longrightarrow\;H_{ij}=-\frac{\hbar^2}{2m}\frac{\delta_{i+1,j}-2\delta_{ij}+\delta_{i-1,j}}{h^2}+V_i\delta_{ij}\end{gathered}$$

<picture><source media="(prefers-color-scheme: dark)" srcset="results/figures/infinite_well_levels-dark.png"><img src="results/figures/infinite_well_levels.png" alt="Infinite square well: energy levels and wavefunctions"></picture>

This is a small Python package for exploring quantum systems on a computer. You describe a system, the code turns its Hamiltonian into a matrix, and the matrix is solved for energies, wavefunctions and time evolution. It covers seven topics, from a particle in a box to the loss of quantum coherence.

A plot that looks right can still be wrong. So each topic compares the computer's answer with an exact result from theory, and also checks properties that must hold for any correct solution: energies are real numbers, probabilities add up to one, and the error shrinks at the expected rate as the grid gets finer.

It is meant for anyone who has met the Schrödinger equation and wants to see how it is solved in practice. You need basic Python, linear algebra and a first course in quantum mechanics.

## Contents

| Topic | What you can study | Checked report |
|---|---|---|
| 1. Infinite square well | Quantised energies, convergence, the uncertainty relation | [report](docs/validation/phase1.md) |
| 2. Harmonic oscillator | Zero point energy, the classical limit | [report](docs/validation/phase2.md) |
| 3. Finite square well | Bound states and leakage into the walls | [report](docs/validation/phase3.md) |
| 4. Tunnelling | Transmission through barriers, resonances | [report](docs/validation/phase4.md) |
| 5. Time evolution | Four ways to step the wavefunction forward in time | [report](docs/validation/phase5.md) |
| 6. Spin 1/2 | Measurement, precession, Rabi oscillations | [report](docs/validation/phase6.md) |
| 7. Density matrices | Mixed states, entanglement, decoherence | [report](docs/validation/phase7.md) |

Phase 4 solves for waves of one fixed energy. If you want to watch a wave packet hit a barrier over time, see my earlier project, [TDSE-simulator](https://github.com/nirbhik-cell/TDSE-simulator). Phase 5 here studies something different: how the time stepping methods compare with each other.

## The infinite square well

A particle is trapped between two walls. The wavefunction is stored at $N$ points between them, and the second derivative is replaced by the difference of neighbouring values. The exact energies are $E_n=n^2\pi^2\hbar^2/2mL^2$, so the error can be measured directly.

- With 500 points the lowest energy is correct to 3 parts in a million. The size of the error matches the formula predicted by theory, $(n\pi h/L)^2/12$, where $h$ is the spacing between points.
- Halving the spacing cuts the error by four. This is called second order convergence, and the measured order is $2.00\pm0.003$ for the first five levels.
- The computed states are orthogonal to each other to about $4\times10^{-16}$, which is the limit of double precision arithmetic.
- The sparse solver, which stores only the nonzero parts of the matrix, takes 7 ms for 1600 points. The ordinary dense solver takes 686 ms.

| Convergence | Energy levels |
|---|---|
| <picture><source media="(prefers-color-scheme: dark)" srcset="results/figures/infinite_well_convergence-dark.png"><img src="results/figures/infinite_well_convergence.png" alt="Relative energy error against grid spacing"></picture> | <picture><source media="(prefers-color-scheme: dark)" srcset="results/figures/infinite_well_energy_comparison-dark.png"><img src="results/figures/infinite_well_energy_comparison.png" alt="Numerical against analytical energies"></picture> |

## The harmonic oscillator

This is a particle on a spring. Its energies form an evenly spaced ladder, $E_n=\hbar\omega(n+\tfrac12)$. The study uses units where $\hbar=m=\omega=1$, on a box wide enough that its walls do not matter.

- The lowest energy is $\hbar\omega/2$ and not zero. A quantum particle cannot sit perfectly still at the bottom.
- The ground state reaches the smallest uncertainty allowed, $\Delta x\,\Delta p=\hbar/2$. Higher states have 3, 5, 7 times that value.
- A classical particle can never go past the point where all its energy is potential energy. The quantum ground state is found beyond that point 15.7% of the time, and this falls to 3.9% for the 40th level.

| Quantum against classical | Levels |
|---|---|
| <picture><source media="(prefers-color-scheme: dark)" srcset="results/figures/oscillator_classical-dark.png"><img src="results/figures/oscillator_classical.png" alt="Quantum and classical oscillator densities"></picture> | <picture><source media="(prefers-color-scheme: dark)" srcset="results/figures/oscillator_levels-dark.png"><img src="results/figures/oscillator_levels.png" alt="Oscillator levels and wavefunctions"></picture> |

## The finite square well

Here the walls have a finite height, so the wavefunction leaks into them. For the well studied ($z_0=10$) there are exactly seven bound states. They are found two independent ways: by solving the matching conditions at the walls, and by diagonalising the matrix.

- The two methods agree to 1 part in 10 million for the ground state and 1 part in 1000 for the highest state.
- The chance of finding the particle outside the well grows from 0.19% for the lowest state to 26.7% for the highest.
- The sudden step in the potential needs care. Each grid point uses the average of the potential over its own small cell.

| Levels and wavefunctions | Graphical solution |
|---|---|
| <picture><source media="(prefers-color-scheme: dark)" srcset="results/figures/finite_well_levels-dark.png"><img src="results/figures/finite_well_levels.png" alt="Finite well levels and wavefunctions"></picture> | <picture><source media="(prefers-color-scheme: dark)" srcset="results/figures/finite_well_graphical-dark.png"><img src="results/figures/finite_well_graphical.png" alt="Graphical solution of the matching conditions"></picture> |

## Tunnelling

A particle meets a barrier higher than its energy. Classically it bounces back. In quantum mechanics part of the wave gets through. The transmission $T$ and reflection $R$ are computed by two independent methods.

- The two methods agree with each other and with textbook formulas, and $R+T=1$ as it must.
- Making a barrier wider reduces transmission exponentially, at the rate theory predicts to six digits.
- Two barriers with a gap between them let a particle through completely at special energies. These match the energy levels of the finite well from the previous section.

| Double barrier | A scattering state |
|---|---|
| <picture><source media="(prefers-color-scheme: dark)" srcset="results/figures/tunnelling_double_barrier-dark.png"><img src="results/figures/tunnelling_double_barrier.png" alt="Double-barrier transmission"></picture> | <picture><source media="(prefers-color-scheme: dark)" srcset="results/figures/tunnelling_state-dark.png"><img src="results/figures/tunnelling_state.png" alt="Scattering state of a square barrier"></picture> |

## Time evolution

Four methods advance the wavefunction in small time steps: the spectral method, Crank-Nicolson, the split operator method and fourth order Runge-Kutta (RK4).

- The error of each shrinks with the step size at the expected rate: second order for Crank-Nicolson and split operator, fourth order for RK4.
- Total probability should never change. Crank-Nicolson and split operator preserve it. RK4 slowly loses it, and becomes wildly unstable if the step is too large.
- Crank-Nicolson also keeps the energy fixed. The split operator method lets the energy wobble slightly without drifting.

| Order in the time step | Revival in the infinite well |
|---|---|
| <picture><source media="(prefers-color-scheme: dark)" srcset="results/figures/dynamics_temporal_order-dark.png"><img src="results/figures/dynamics_temporal_order.png" alt="Error against time step for three propagators"></picture> | <picture><source media="(prefers-color-scheme: dark)" srcset="results/figures/dynamics_revival-dark.png"><img src="results/figures/dynamics_revival.png" alt="Quantum carpet and return probability"></picture> |

## Spin 1/2

Spin is the simplest quantum system, with only two states. There is no grid here, just $2\times2$ matrices, and almost everything has an exact formula to compare with.

- Simulated Stern-Gerlach measurements give "spin up" with probability $\cos^2(\alpha/2)$, within normal statistical scatter.
- Rotating a spin by a full turn flips the sign of its state. Two full turns bring it back.
- In a magnetic field the spin precesses. For an electron in 1 tesla the frequency is 28.025 GHz.
- A rotating field flips the spin back and forth (Rabi oscillation), matching the exact formula to about 2 parts in a billion.

| Larmor precession on the Bloch sphere | Rabi oscillations |
|---|---|
| <picture><source media="(prefers-color-scheme: dark)" srcset="results/figures/spin_bloch_larmor-dark.png"><img src="results/figures/spin_bloch_larmor.png" alt="Larmor precession on the Bloch sphere"></picture> | <picture><source media="(prefers-color-scheme: dark)" srcset="results/figures/spin_rabi-dark.png"><img src="results/figures/spin_rabi.png" alt="Rabi oscillations"></picture> |

## Density matrices and decoherence

A single wavefunction cannot describe a system that is entangled with something else. A density matrix can. This part shows how a quantum system loses its "quantumness" when it interacts with its surroundings.

- Four standard models of noise are checked to be physically allowed.
- The equation for a noisy system (the Lindblad equation) agrees with the Bloch equations used in magnetic resonance.
- Entanglement between two particles can disappear completely after a finite time.
- A spin connected to 12 other spins loses its coherence far more thoroughly than one connected to a single spin, even though the whole group still evolves reversibly.

| Decay of entanglement | Decoherence by a spin environment |
|---|---|
| <picture><source media="(prefers-color-scheme: dark)" srcset="results/figures/density_entanglement-dark.png"><img src="results/figures/density_entanglement.png" alt="Concurrence against time"></picture> | <picture><source media="(prefers-color-scheme: dark)" srcset="results/figures/density_central_spin-dark.png"><img src="results/figures/density_central_spin.png" alt="Coherence of a qubit coupled to a spin environment"></picture> |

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

The package itself needs only NumPy, SciPy and Matplotlib. The `dev` option adds the testing tools and Jupyter. The `docs` option adds what the website builder needs.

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

By default the code uses units where $\hbar=m=1$. For physical units pass `units=si()`, for example `InfiniteSquareWell(length=1e-9, units=si())`. Units are never converted behind your back.

## Notebooks

The seven notebooks in [notebooks/](notebooks/) are the easiest place to start. Each reads like a lab report: the physics, the method, the code, the plots and what they mean. Open them with `jupyter lab notebooks/`.

## Reproducing the figures

```text
python scripts/generate_figures.py      # infinite well figures
python scripts/run_convergence.py       # infinite well convergence and timings
python scripts/oscillator_study.py      # harmonic oscillator
python scripts/finite_well_study.py     # finite well
python scripts/tunnelling_study.py      # tunnelling
python scripts/dynamics_study.py        # time evolution
python scripts/spin_study.py            # spin
python scripts/decoherence_study.py     # density matrices
python docs/build_site.py               # website source for Jekyll, in site/
```

Figures go to `results/figures/` and the numbers behind them to `results/data/`.

## Folder layout

```text
quantum_mechanics/
  constants.py, units.py    physical constants and unit systems
  numerical/                grids, matrices, eigenvalue solvers, convergence studies
  systems/                  the wells and the oscillator
  observables/              averages and uncertainties
  scattering/               transmission and reflection
  dynamics/                 time stepping
  spin/                     two state systems
  density/                  density matrices and noise
  visualization/            plots in light and dark themes
tests/        automatic checks
scripts/      figure and data generation
notebooks/    lab reports
docs/         theory, validation reports, website builder
results/      generated figures and data
```

More on how the pieces fit together is in [docs/architecture/overview.md](docs/architecture/overview.md).

## Testing

```text
pytest
ruff check . && ruff format --check .
```

There are 302 tests. They compare results with exact theory, not with saved output from an earlier run, so they can catch a wrong answer that has been wrong from the start.

## Theory notes

- [Infinite square well](docs/theory/infinite_well.md)
- [Finite differences and eigenvalue solvers](docs/numerical_methods/finite_differences.md)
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
