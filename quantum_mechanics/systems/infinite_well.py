r"""The infinite square well.

.. math::
    V(x) = 0 \;(0 < x < L), \qquad V = \infty \text{ otherwise}

Exact solution: :math:`\psi_n = \sqrt{2/L}\,\sin(n\pi x/L)`,
:math:`E_n = n^2 \pi^2 \hbar^2 / (2 m L^2)`, :math:`n = 1, 2, \dots`
"""

from __future__ import annotations

import numpy as np

from quantum_mechanics.systems.base import QuantumSystem1D
from quantum_mechanics.units import DIMENSIONLESS, UnitSystem


class InfiniteSquareWell(QuantumSystem1D):
    """Particle in a box of width ``length`` with hard walls at x = 0 and x = length."""

    def __init__(self, length: float = 1.0, units: UnitSystem = DIMENSIONLESS) -> None:
        super().__init__(units)
        if length <= 0:
            raise ValueError("length must be positive")
        self.length = float(length)

    @property
    def x_min(self) -> float:
        return 0.0

    @property
    def x_max(self) -> float:
        return self.length

    def potential(self, x: np.ndarray) -> np.ndarray:
        # Inside the box V = 0; the walls are the Dirichlet boundary condition of the grid.
        return np.zeros_like(np.asarray(x, dtype=float))

    def analytic_energies(self, n_states: int) -> np.ndarray:
        n = np.arange(1, n_states + 1)
        return n**2 * np.pi**2 * self.units.hbar**2 / (2.0 * self.units.mass * self.length**2)

    def discrete_energies(self, n_points: int, n_states: int) -> np.ndarray:
        r"""Exact eigenvalues of the *finite-difference matrix* (not of the continuum problem).

        The tridiagonal matrix has eigenvectors :math:`\sin(n\pi j/(N+1))` and eigenvalues
        :math:`\frac{\hbar^2}{m h^2}\bigl(1 - \cos\frac{n\pi}{N+1}\bigr)`. The numerical solver must
        reproduce these to rounding error, which separates solver error from discretisation error.
        """
        n = np.arange(1, n_states + 1)
        h = self.length / (n_points + 1)
        return (self.units.hbar**2 / (self.units.mass * h**2)) * (
            1.0 - np.cos(n * np.pi / (n_points + 1))
        )

    def analytic_wavefunction(self, n: int, x: np.ndarray) -> np.ndarray:
        if n < 1:
            raise ValueError("n must be >= 1")
        x = np.asarray(x, dtype=float)
        return np.sqrt(2.0 / self.length) * np.sin(n * np.pi * x / self.length)

    # --- exact moments, used to validate the observables ---------------------------------------
    def exact_position_uncertainty(self, n: int) -> float:
        r""":math:`\Delta x = L\sqrt{1/12 - 1/(2 n^2 \pi^2)}`."""
        return self.length * np.sqrt(1.0 / 12.0 - 1.0 / (2.0 * n**2 * np.pi**2))

    def exact_momentum_uncertainty(self, n: int) -> float:
        r""":math:`\Delta p = n\pi\hbar/L` (and :math:`\langle p\rangle = 0`)."""
        return n * np.pi * self.units.hbar / self.length
