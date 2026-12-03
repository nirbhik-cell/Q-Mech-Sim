"""Base class for one-dimensional bound-state systems."""

from __future__ import annotations

from abc import ABC, abstractmethod

import numpy as np

from quantum_mechanics.numerical.eigensolvers import EigenResult, Method, solve_lowest
from quantum_mechanics.numerical.grids import Grid1D
from quantum_mechanics.numerical.hamiltonian import build_hamiltonian
from quantum_mechanics.units import DIMENSIONLESS, UnitSystem


class QuantumSystem1D(ABC):
    """A particle in 1D with a known potential on a finite computational box.

    Subclasses provide the box, the potential and (where known) the exact solution, so that every
    numerical result can be compared with theory.
    """

    #: Quantum number of the ground state (1 for the box, 0 for the oscillator).
    first_quantum_number: int = 1

    def __init__(self, units: UnitSystem = DIMENSIONLESS) -> None:
        self.units = units

    @property
    @abstractmethod
    def x_min(self) -> float: ...

    @property
    @abstractmethod
    def x_max(self) -> float: ...

    @abstractmethod
    def potential(self, x: np.ndarray) -> np.ndarray:
        """Potential energy V(x) at the given points, in the system's energy unit."""

    @abstractmethod
    def analytic_energies(self, n_states: int) -> np.ndarray:
        """Exact lowest ``n_states`` energies (ascending)."""

    @abstractmethod
    def analytic_wavefunction(self, n: int, x: np.ndarray) -> np.ndarray:
        """Exact normalised eigenfunction with quantum number ``n``.

        The ground state has ``n = first_quantum_number``.
        """

    def make_grid(self, n_points: int) -> Grid1D:
        return Grid1D(self.x_min, self.x_max, n_points)

    def grid_potential(self, grid: Grid1D) -> np.ndarray:
        """Potential values used on the diagonal of H for this grid.

        Defaults to point samples ``V(x_j)``. Systems with a discontinuous potential override this
        (the finite well uses cell averages) so convergence does not depend on where the step falls
        relative to the grid points.
        """
        return self.potential(grid.x)

    def solve(
        self, n_points: int, n_states: int = 5, method: Method = "sparse", tol: float = 0.0
    ) -> EigenResult:
        """Solve the Schrödinger equation on ``n_points`` interior grid points."""
        grid = self.make_grid(n_points)
        H = build_hamiltonian(grid, self.grid_potential(grid), self.units)
        return solve_lowest(H, grid, n_states=n_states, method=method, tol=tol)

    def relative_energy_errors(self, result: EigenResult) -> np.ndarray:
        """|E_numeric - E_exact| / |E_exact| for each computed level."""
        exact = self.analytic_energies(result.n_states)
        return np.abs(result.energies - exact) / np.abs(exact)

    def eigenfunction_errors(self, result: EigenResult) -> np.ndarray:
        """Max |psi_numeric - psi_exact| over the grid for each level.

        Eigenvectors are only defined up to a sign, so the exact function is sign-aligned with
        the numerical one (by the sign of their overlap) before subtracting.
        """
        x = result.grid.x
        errors = np.empty(result.n_states)
        for k in range(result.n_states):
            exact = self.analytic_wavefunction(self.first_quantum_number + k, x)
            sign = 1.0 if np.dot(result.states[:, k], exact) >= 0 else -1.0
            errors[k] = np.max(np.abs(result.states[:, k] - sign * exact))
        return errors
