"""Standard deviations and the Heisenberg uncertainty product."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from quantum_mechanics.observables.momentum import mean_momentum, mean_momentum_squared
from quantum_mechanics.observables.position import mean_position, mean_position_squared
from quantum_mechanics.units import DIMENSIONLESS, UnitSystem


@dataclass(frozen=True)
class Uncertainties:
    mean_x: float
    mean_p: float
    delta_x: float
    delta_p: float
    hbar: float

    @property
    def product(self) -> float:
        """Delta x * Delta p."""
        return self.delta_x * self.delta_p

    @property
    def product_over_minimum(self) -> float:
        """(Delta x * Delta p) / (hbar / 2); at least 1 by the uncertainty principle."""
        return self.product / (self.hbar / 2.0)


def uncertainties(
    psi: np.ndarray, x: np.ndarray, spacing: float, units: UnitSystem = DIMENSIONLESS
) -> Uncertainties:
    """<x>, <p>, Delta x and Delta p for a normalised state sampled on the grid ``x``."""
    mx = mean_position(psi, x, spacing)
    mx2 = mean_position_squared(psi, x, spacing)
    mp = mean_momentum(psi, spacing, units)
    mp2 = mean_momentum_squared(psi, spacing, units)
    return Uncertainties(
        mean_x=mx,
        mean_p=mp,
        delta_x=float(np.sqrt(max(mx2 - mx**2, 0.0))),
        delta_p=float(np.sqrt(max(mp2 - mp**2, 0.0))),
        hbar=units.hbar,
    )
