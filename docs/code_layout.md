# How the code is organised

```text
quantum_mechanics/
  constants.py, units.py    physical constants; dimensionless or SI units
  numerical/                grids, finite differences, Hamiltonian, eigenvalue solvers, convergence
  systems/                  a shared base class and one module for each bound system
  observables.py            averages, position, momentum, uncertainty
  scattering/               transfer matrices, exact formulas, grid scattering
  dynamics/                 time stepping methods and exact solutions to compare with
  spin/                     spin 1/2: Pauli matrices, Bloch sphere, measurement, precession
  density/                  density matrices, noise channels, Lindblad equation, spin environment
  visualization/            plot styles and figures
```

## Design choices

### Maths and physics are kept apart

The `numerical` folder knows nothing about any particular system. It builds matrices and solves them. A physical system, such as the finite well, only has to supply its potential, the size of its box and, where one exists, its exact solution. To add a new system, subclass `QuantumSystem1D`. If the potential has sudden jumps, also override `grid_potential`, as the finite well does.

### Bound states and scattering are separate

A bound particle has only certain allowed energies, which come from an eigenvalue problem. A scattering particle can have any energy, and the question is how much gets through. These need different methods, so they live in `systems/` and `scattering/`. Both use the same grid and units.

### All time stepping methods look the same

Each method has a `step(psi, t, dt)` function. A single function, `evolve`, runs any of them and records the probability, energy and average position along the way. Every method acts on exactly the same matrix, so any difference between their results comes from the time stepping alone. The spectral method is exact for that matrix and serves as the reference.

### Spin and density matrices do not use a grid

A spin has two states, so it needs only $2\times2$ matrices. The `density/` folder builds on `spin/`. The Lindblad equation and the Bloch equations are written separately, so each one checks the other.

### Walls are built into the grid

The grid stores only the points between the two walls, and the wavefunction is zero at the walls. This also gives the infinite well an exact formula for its grid energies, which separates the error of the solver from the error of the grid.

### Units are stated, never assumed

Every system accepts a unit system. The default sets $\hbar=m=1$. SI units are available.

### Two solvers

The normal solver is sparse: it stores and uses only the nonzero entries, which is fast. A dense solver is kept as an independent check.

### Figures come in two themes

`save_both` writes a light and a dark version of each figure, so the website can match the reader's theme.

## The website

The interactive demos are plain JavaScript files in `docs/jekyll/assets/demos/`. They repeat a few short formulas from the Python package so that they run in the browser. To add one, write `<name>.js` there, call `QMDemo.mount("<name>", ...)` in it and set `demo="<name>"` on the page in `docs/build_site.py`.

The website is built in two steps. `docs/build_site.py` turns the Markdown files into pages in `site/`. Jekyll then wraps each page in the layout from `docs/jekyll/_layouts/`, which borrows the style of nirbhik-cell.github.io, and writes the finished site to `_site/`. The first step is in Python because it also protects the maths and pairs the light and dark figures.

The workflow in `.github/workflows/pages.yml` runs both steps on GitHub Actions and publishes the result. In the repository settings, set Pages to deploy from GitHub Actions.
