r"""Expectation values and uncertainties of a wavefunction sampled on a uniform grid.

Integrals over x become sums over the interior points times the spacing h. Momentum uses central
differences,

.. math::
    \langle p\rangle = -i\hbar\,\langle\psi|D_1|\psi\rangle, \qquad
    \langle p^2\rangle = -\hbar^2\,\langle\psi|D_2|\psi\rangle .

D_2 is the same matrix as in the Hamiltonian, so <p^2> = 2m<T> holds exactly on the grid.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp

from quantum_mechanics.numerical.finite_difference import (
    first_derivative_matrix,
    second_derivative_matrix,
)
from quantum_mechanics.units import DIMENSIONLESS, UnitSystem


def inner_product(phi: np.ndarray, psi: np.ndarray, spacing: float) -> complex:
    """<phi|psi>."""
    return complex(np.vdot(phi, psi) * spacing)


def norm_squared(psi: np.ndarray, spacing: float) -> float:
    """<psi|psi>, equal to 1 for a normalised state."""
    return float(np.sum(np.abs(psi) ** 2) * spacing)


def expectation(psi: np.ndarray, operator: sp.spmatrix | np.ndarray, spacing: float) -> complex:
    """<psi|A|psi> for a matrix A acting on the grid values."""
    return inner_product(psi, operator @ psi, spacing)


def expectation_diagonal(psi: np.ndarray, values: np.ndarray, spacing: float) -> float:
    """<psi|f(x)|psi>, where ``values`` holds f at the grid points."""
    return float(np.sum(np.abs(psi) ** 2 * values) * spacing)


def mean_position(psi: np.ndarray, x: np.ndarray, spacing: float) -> float:
    return expectation_diagonal(psi, x, spacing)


def mean_position_squared(psi: np.ndarray, x: np.ndarray, spacing: float) -> float:
    return expectation_diagonal(psi, x**2, spacing)


def mean_momentum(psi: np.ndarray, spacing: float, units: UnitSystem = DIMENSIONLESS) -> float:
    D1 = first_derivative_matrix(psi.size, spacing)
    return float((-1j * units.hbar * expectation(psi, D1, spacing)).real)


def mean_momentum_squared(
    psi: np.ndarray, spacing: float, units: UnitSystem = DIMENSIONLESS
) -> float:
    D2 = second_derivative_matrix(psi.size, spacing)
    return float((-(units.hbar**2) * expectation(psi, D2, spacing)).real)


def probability_in_interval(psi: np.ndarray, x: np.ndarray, lo: float, hi: float) -> float:
    """Probability of finding the particle in [lo, hi], clipped to the grid.

    The density is interpolated linearly to the two ends before using the trapezoid rule, so the
    result is second order in h and does not jump as an end crosses a grid point.
    """
    if hi < lo:
        raise ValueError("hi must be >= lo")
    rho = np.abs(psi) ** 2
    lo, hi = max(lo, float(x[0])), min(hi, float(x[-1]))
    if hi <= lo:
        return 0.0
    inside = (x > lo) & (x < hi)
    xs = np.concatenate(([lo], x[inside], [hi]))
    rs = np.concatenate(([np.interp(lo, x, rho)], rho[inside], [np.interp(hi, x, rho)]))
    return float(np.trapezoid(rs, xs))


@dataclass(frozen=True)
class Uncertainties:
    mean_x: float
    mean_p: float
    delta_x: float
    delta_p: float
    hbar: float

    @property
    def product(self) -> float:
        return self.delta_x * self.delta_p

    @property
    def product_over_minimum(self) -> float:
        """Delta x Delta p divided by hbar/2, so the uncertainty principle says this is >= 1."""
        return self.product / (self.hbar / 2.0)


def uncertainties(
    psi: np.ndarray, x: np.ndarray, spacing: float, units: UnitSystem = DIMENSIONLESS
) -> Uncertainties:
    """<x>, <p>, Delta x and Delta p of a normalised state."""
    mx = mean_position(psi, x, spacing)
    mp = mean_momentum(psi, spacing, units)
    var_x = mean_position_squared(psi, x, spacing) - mx**2
    var_p = mean_momentum_squared(psi, spacing, units) - mp**2
    return Uncertainties(
        mean_x=mx,
        mean_p=mp,
        delta_x=float(np.sqrt(max(var_x, 0.0))),
        delta_p=float(np.sqrt(max(var_p, 0.0))),
        hbar=units.hbar,
    )
