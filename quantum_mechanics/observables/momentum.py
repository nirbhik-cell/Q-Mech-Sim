r"""Momentum moments from finite differences.

:math:`\langle p\rangle = -i\hbar \langle\psi|D_1|\psi\rangle` with the central first-derivative
matrix, and :math:`\langle p^2\rangle = -\hbar^2\langle\psi|D_2|\psi\rangle`. Using the same
:math:`D_2` as the Hamiltonian makes :math:`\langle p^2\rangle = 2m\langle T\rangle` hold exactly
for the discrete problem.
"""

from __future__ import annotations

import numpy as np

from quantum_mechanics.numerical.finite_difference import (
    first_derivative_matrix,
    second_derivative_matrix,
)
from quantum_mechanics.observables.expectation import expectation
from quantum_mechanics.units import DIMENSIONLESS, UnitSystem


def mean_momentum(psi: np.ndarray, spacing: float, units: UnitSystem = DIMENSIONLESS) -> float:
    D1 = first_derivative_matrix(psi.size, spacing)
    return float((-1j * units.hbar * expectation(psi, D1, spacing)).real)


def mean_momentum_squared(
    psi: np.ndarray, spacing: float, units: UnitSystem = DIMENSIONLESS
) -> float:
    D2 = second_derivative_matrix(psi.size, spacing)
    return float((-(units.hbar**2) * expectation(psi, D2, spacing)).real)
